"""API for creating and inspecting run-local variant indexes."""
import json
import logging
import math
import re
import sqlite3
import threading
from pathlib import Path
from urllib.parse import unquote

from fastapi import APIRouter, BackgroundTasks, Body, Header, HTTPException, Query, Request, Response
from fastapi.responses import JSONResponse, StreamingResponse
from pydantic import BaseModel, Field, PositiveInt
from starlette.concurrency import run_in_threadpool

from helper_next.api.samplesheet import consume_picker_selection
from helper_next.core import analysis_history as history
from helper_next.core import external_vcf
from helper_next.core import acmg_context
from helper_next.core import acmg_classification_store
from helper_next.core import acmg_automatic_store
from helper_next.core import sample_table_cache, sample_variant_view
from helper_next.core.acmg_transcripts import primary_chromosome
from helper_next.core.variant_import import ArchivedRunImportError, create_archived_run
from helper_prioritization import apply_clinvar_evidence
from helper_variants.clinvar_adapter import LocalEvidence
from helper_variants import gene_phenotype
from helper_variants import gnomad_frequency
from helper_variants import gnomad_enrichment
from helper_variants import run_evidence
from helper_variants import indexer as variant_indexer
from helper_variants import igv
from helper_variants import liftover
from helper_variants import panelapp
from helper_variants import query as variant_query
from helper_variants import secondary_findings
from helper_variants import source_registry
from helper_variants import store as variant_store
from helper_variants.table_transport import compact_table


router = APIRouter(prefix="/api/variants", tags=["variants"])
_active = set()
_active_lock = threading.Lock()


@router.get("/knowledge/sources")
def knowledge_sources():
    return source_registry.catalog()


@router.get("/knowledge/panelapp/panels")
def panelapp_panels(q: str, limit: int = Query(20, ge=1, le=50)):
    try:
        return panelapp.search_panels(q, limit=limit)
    except panelapp.PanelAppError as exc:
        raise HTTPException(status_code=400 if "requires" in str(exc) else 502, detail=str(exc))


@router.get("/knowledge/panelapp/panels/{panel_id}")
def panelapp_panel(panel_id: int, version: str = ""):
    try:
        return panelapp.panel_detail(panel_id, version=version)
    except panelapp.PanelAppError as exc:
        raise HTTPException(status_code=400 if "invalid" in str(exc) else 502, detail=str(exc))


@router.get("/knowledge/gene-panels")
def gene_panel_catalog():
    sf_panels = secondary_findings.catalog()
    warning = ""
    try:
        remote = panelapp.list_panels()
        panelapp_panels = [{**item, "source": "panelapp"} for item in remote["panels"]]
        synced_at = remote.get("synced_at", "")
        cache_path = remote.get("cache_path", "")
    except panelapp.PanelAppError as exc:
        panelapp_panels = []
        synced_at = ""
        cache_path = str(panelapp.cache_path())
        warning = str(exc)
    return {
        "panels": sf_panels + panelapp_panels, "panelapp_count": len(panelapp_panels),
        "sf_count": len(sf_panels), "synced_at": synced_at, "cache_path": cache_path,
        "warning": warning,
    }


@router.post("/knowledge/gene-panels/sync")
def sync_gene_panel_catalog():
    try:
        return panelapp.sync_panels()
    except panelapp.PanelAppError as exc:
        raise HTTPException(status_code=429 if "429" in str(exc) else 502, detail=str(exc))


@router.get("/knowledge/gene-panels/{source}/{identifier}")
def gene_panel_detail(source: str, identifier: str):
    if source == "acmg":
        detail = secondary_findings.detail(identifier)
        if detail is None:
            raise HTTPException(status_code=404, detail="ACMG SF panel version not found")
        return detail
    if source == "panelapp":
        try:
            return {**panelapp.panel_detail(identifier), "source": "panelapp"}
        except panelapp.PanelAppError as exc:
            raise HTTPException(status_code=429 if "429" in str(exc) else 502, detail=str(exc))
    raise HTTPException(status_code=404, detail="gene panel source not found")


class ArchivedRunRequest(BaseModel):
    picker_id: str
    name: str
    reference_build: str
    panel: str = ""


class CarrierCountsRequest(BaseModel):
    variant_ids: list[PositiveInt] = Field(..., min_items=1, max_items=200)


def _record(identifier):
    try:
        record = external_vcf.get(identifier) if identifier.startswith("external-") else history.get(identifier)
    except ValueError:
        raise HTTPException(status_code=404, detail="External VCF source not found")
    if record is None:
        raise HTTPException(status_code=404, detail="Archived analysis not found")
    return record


def _database(record):
    database = variant_indexer.index_path(record["run_dir"])
    if not database.is_file():
        raise HTTPException(status_code=409, detail="Variant index is not available for this run")
    return database


def _entry(identifier):
    record = _record(identifier)
    return {
        "kind": "external" if record.get("source_type") == "EXTERNAL_UPLOAD" else "analysis", "record": record,
        "database": variant_indexer.index_path(record["run_dir"]),
        "run_id": record.get("run_id", ""), "identifier": identifier,
    }


def _entry_database(entry):
    if not entry["database"].is_file():
        raise HTTPException(status_code=409, detail="Variant index is not available for this run")
    return entry["database"]


def _physical_run_key(record):
    return str(Path(record["run_dir"]).expanduser().resolve())


def _public_run(record):
    pipeline = record.get("pipeline_config", {})
    request = record.get("request", {})
    pipeline_name = pipeline.get("id", "") if isinstance(pipeline, dict) else ""
    if not pipeline_name and request.get("pipeline_path"):
        pipeline_name = Path(request["pipeline_path"]).stem
    sample_names = {
        str(row.get("sample_name") or row.get("sample_id"))
        for row in record.get("samples", [])
        if isinstance(row, dict) and (row.get("sample_name") or row.get("sample_id"))
    }
    return {
        "history_id": record["id"],
        "run_id": record.get("run_id", ""),
        "status": record.get("status", ""),
        "created_at": record.get("started_at") or record.get("created_at", ""),
        "reference_build": variant_indexer.reference_build(record),
        "panel": request.get("gene_panel_design", ""),
        "pipeline": pipeline_name,
        "sample_count": len(sample_names),
    }


def _used_tools(record):
    pipeline = record.get("pipeline_config", {})
    tools_config = record.get("tools_config", {})
    if not isinstance(pipeline, dict):
        return []
    resolved = pipeline.get("resolved_tools", {})
    if not isinstance(resolved, dict) or not resolved:
        resolved = {
            step: pipeline.get(step, {})
            for step in pipeline.get("workflow", record.get("workflow", []))
            if isinstance(pipeline.get(step), dict)
        }
    found = {}

    def visit(value, step, operation=""):
        if isinstance(value, dict):
            tool = value.get("tool")
            if tool:
                configured = tools_config.get(tool, {}) if isinstance(tools_config, dict) else {}
                configured = configured if isinstance(configured, dict) else {}
                version = str(value.get("version") or configured.get("version") or configured.get("versione") or "")
                key = (str(tool), version)
                item = found.setdefault(key, {"name": str(tool), "version": version, "uses": []})
                use = {"step": str(step), "operation": str(operation or "tool")}
                if use not in item["uses"]:
                    item["uses"].append(use)
            for child_key, child in value.items():
                if child_key not in ("invocation", "args", "resolved_args"):
                    visit(child, step, operation or child_key)
        elif isinstance(value, list):
            for child in value:
                visit(child, step, operation)

    for step, config in resolved.items():
        visit(config, step)
    return sorted(found.values(), key=lambda item: item["name"].lower())


@router.get("/knowledge/gene-phenotypes/{gene}")
def gene_phenotypes(gene: str, background_tasks: BackgroundTasks,
                    hgnc_id: str = Query("", max_length=32)):
    gene = str(gene).strip()
    if not gene or len(gene) > 64:
        raise HTTPException(status_code=422, detail="Gene symbol must contain 1 to 64 characters")
    result = gene_phenotype.query_gene(gene, hgnc_id)
    cache = result["cache"]
    if cache["status"] != "ready" or cache.get("stale"):
        if gene_phenotype.begin_refresh():
            background_tasks.add_task(_refresh_gene_phenotype_cache)
        cache["refreshing"] = True
    else:
        constraint = result.get("gene_constraint", {})
        if constraint.get("status") == "missing" or constraint.get("stale"):
            if gene_phenotype.begin_constraint_refresh(gene):
                background_tasks.add_task(_refresh_gene_constraint, gene)
            constraint["refreshing"] = True
    return result


@router.post("/knowledge/gene-phenotypes/refresh", status_code=202)
def refresh_gene_phenotypes(background_tasks: BackgroundTasks):
    if not gene_phenotype.begin_refresh():
        return {"status": "refreshing", "cache": gene_phenotype.cache_status()}
    background_tasks.add_task(_refresh_gene_phenotype_cache)
    return {"status": "refreshing", "cache": gene_phenotype.cache_status()}


def _refresh_gene_phenotype_cache():
    try:
        gene_phenotype.refresh_cache()
    except Exception:
        logging.getLogger(__name__).exception("Cannot refresh the gene-phenotype cache")
    finally:
        gene_phenotype.finish_refresh()


def _refresh_gene_constraint(gene):
    try:
        gene_phenotype.refresh_gnomad_constraint(gene)
    except Exception:
        logging.getLogger(__name__).exception(
            "Cannot refresh gnomAD constraint data for %s", gene
        )
    finally:
        gene_phenotype.finish_constraint_refresh(gene)


@router.get("/runs")
def indexed_variant_runs():
    runs = []
    seen_run_dirs = set()
    for record in history.list_runs():
        physical_key = _physical_run_key(record)
        if physical_key in seen_run_dirs:
            continue
        seen_run_dirs.add(physical_key)
        database = variant_indexer.index_path(record["run_dir"])
        summary = None
        try:
            status = _index_progress(record)
            if database.is_file():
                summary = variant_query.run_summary(database)
        except (OSError, sqlite3.Error, ValueError) as exc:
            status = {"status": "failed", "error": str(exc)}
        public_run = _public_run(record)
        runs.append({
            "history_id": record["id"], "run_id": record.get("run_id", ""),
            "created_at": public_run["created_at"], "run_status": record.get("status", ""),
            "index_status": status["status"], "summary": summary,
            "priority_preparation": status.get("priority_preparation"),
            "panel": public_run["panel"], "pipeline": public_run["pipeline"],
            "reference_build": public_run["reference_build"],
            "sample_count": public_run["sample_count"],
        })
    external = external_vcf.public_sources()
    for item in external:
        progress = _index_progress(external_vcf.get(item['history_id']))
        item.update(index_status=progress['status'], priority_preparation=progress.get('priority_preparation'))
    return {"runs": runs + external}


@router.post("/external-sources", status_code=201)
async def upload_external_vcf(request: Request, filename: str = Header(..., alias="X-VCF-Filename"), assembly: str = Query(...),
                              background_tasks: BackgroundTasks = None):
    """Raw streamed file body avoids multipart buffering and synthetic run history."""
    identifier = None
    try:
        filename = unquote(filename, errors="strict")
        if assembly not in ("GRCh37", "GRCh38"):
            raise ValueError("Explicit GRCh37 or GRCh38 confirmation is required")
        identifier, path = external_vcf.allocate(filename)
        size = 0
        with path.open("xb") as handle:
            async for chunk in request.stream():
                size += len(chunk)
                if size > external_vcf.MAX_UPLOAD:
                    raise HTTPException(status_code=413, detail="VCF upload size limit exceeded")
                handle.write(chunk)
        record = await run_in_threadpool(external_vcf.finish, identifier, path, filename, assembly)
        if background_tasks is not None:
            try:
                _queue_run_priority(variant_indexer.index_path(record['run_dir']), record, background_tasks)
            except (OSError, sqlite3.Error, ValueError):
                # A failed evidence job must not discard a successfully indexed upload.
                logging.getLogger(__name__).exception('Cannot queue evidence for external source %s', identifier)
        return {"source_id": identifier, "source_type": "EXTERNAL_UPLOAD", "sha256": record["sha256"]}
    except HTTPException:
        if identifier:
            external_vcf.discard(identifier)
        raise
    except (OSError, ValueError, EOFError) as exc:
        if identifier:
            external_vcf.discard(identifier)
        raise HTTPException(status_code=422, detail=str(exc))
    except BaseException:
        if identifier:
            external_vcf.discard(identifier)
        raise


@router.post("/archived-runs", status_code=202)
def add_archived_variant_run(payload: ArchivedRunRequest, background_tasks: BackgroundTasks):
    files = consume_picker_selection(payload.picker_id)
    try:
        record = create_archived_run(
            files, payload.name, payload.reference_build, payload.panel
        )
    except (OSError, ArchivedRunImportError) as exc:
        raise HTTPException(status_code=400, detail=str(exc))
    physical_key = _physical_run_key(record)
    with _active_lock:
        _active.add(physical_key)
    background_tasks.add_task(_index_in_background, record["id"], physical_key, record)
    return {
        "status": "indexing", "history_id": record["id"],
        "run_id": record["run_id"], "artifacts": len(record["variant_sources"]),
    }


@router.get("/runs/{identifier}/index-status")
def variant_index_status(identifier: str, background_tasks: BackgroundTasks = None):
    record = _record(identifier)
    try:
        result = _index_progress(record)
        preparation = result.get('priority_preparation') or {}
        if preparation.get('status') == 'interrupted' and background_tasks is not None:
            _queue_run_priority(variant_indexer.index_path(record['run_dir']), record, background_tasks)
            result = _index_progress(record)
    except (OSError, sqlite3.Error, ValueError) as exc:
        raise HTTPException(status_code=409, detail=str(exc))
    result.update({"history_id": identifier, "run_id": record.get("run_id", "")})
    return result


def _index_progress(record):
    result = variant_indexer.index_status(record['run_dir'])
    result['phase'] = 'indexing'
    if result['status'] == 'complete':
        preparation = run_evidence.status(variant_indexer.index_path(record['run_dir']), record)
        result['priority_preparation'] = preparation
        result['phase'] = 'priority_evidence'
        if preparation['status'] in ('queued', 'running', 'interrupted'):
            result['status'] = 'indexing'
        elif preparation['status'] in ('complete', 'partial'):
            result['phase'] = 'ready'
    with _active_lock:
        if _physical_run_key(record) in _active:
            result['status'] = 'indexing'
    return result


@router.get('/runs/{identifier}/priority-evidence')
def run_priority_evidence_status(identifier: str, background_tasks: BackgroundTasks = None):
    entry = _entry(identifier)
    database = _entry_database(entry)
    result = run_evidence.status(database, entry.get('record', {}))
    if background_tasks is not None and (result['status'] == 'interrupted' or result.get('acmg_upgrade')):
        result = _queue_run_priority(database, entry.get('record') or {}, background_tasks)
    return result


@router.post('/runs/{identifier}/priority-evidence', status_code=202)
def start_run_priority_evidence(identifier: str, background_tasks: BackgroundTasks,
                                force: bool = False, retry: bool = False):
    entry = _entry(identifier)
    try:
        return _queue_run_priority(_entry_database(entry), entry.get('record') or {}, background_tasks, force=force, retry=retry)
    except (OSError, sqlite3.Error, ValueError) as exc:
        raise HTTPException(status_code=409, detail=str(exc))


def _queue_run_priority(database, record, background_tasks, *, force=False, retry=False):
    return run_evidence.schedule(database, record,
        lambda function, *args: background_tasks.add_task(run_evidence.launch, function, *args), force=force, retry=retry)


def recover_run_priority_preparations():
    """Resume only previously queued/interrupted work, never acquire new runs on startup."""
    records = history.list_runs() + external_vcf.list_sources()
    seen = set()
    for record in records:
        key = _physical_run_key(record)
        if key in seen:
            continue
        seen.add(key)
        database = variant_indexer.index_path(record['run_dir'])
        if not database.is_file():
            continue
        try:
            run_evidence.recover(database, record)
        except (OSError, sqlite3.Error, ValueError):
            logging.getLogger(__name__).exception('Cannot resume Priority preparation for %s', record.get('id'))


@router.get("/runs/{identifier}/samples")
def variant_samples(identifier: str):
    entry = _entry(identifier)
    try:
        database = _entry_database(entry)
        samples = variant_query.list_samples(database)
        paged = sample_variant_view.page_mode_samples(samples)
        for sample in samples:
            sample["paged_variants"] = sample["sample_id"] in paged
        return {
            "history_id": identifier, "run_id": entry["run_id"],
            "run": _public_run(entry["record"]),
            "summary": variant_query.run_summary(database),
            "samples": samples,
        }
    except (OSError, sqlite3.Error, ValueError) as exc:
        raise HTTPException(status_code=409, detail=str(exc))


@router.get("/runs/{identifier}/tools")
def variant_run_tools(identifier: str):
    record = _record(identifier)
    return {
        "history_id": identifier, "run_id": record.get("run_id", ""),
        "pipeline": _public_run(record)["pipeline"], "tools": _used_tools(record),
    }


@router.get("/runs/{identifier}/samples/{sample_id}/igv-manifest")
def sample_igv_manifest(identifier: str, sample_id: int):
    entry = _entry(identifier)
    sample = _igv_sample(entry, sample_id)
    try:
        payload, _ = igv.manifest(entry["record"], sample)
    except igv.IgvResourceError as exc:
        raise HTTPException(status_code=409, detail=str(exc)) from exc
    resource_base = (
        f"{router.prefix}/runs/{identifier}/samples/{sample_id}/igv-files"
    )
    reference = dict(payload["reference"])
    if reference.get("local"):
        reference["fasta_url"] = f"{resource_base}/reference"
        reference["index_url"] = f"{resource_base}/reference-index"
        if reference.get("compressed_index_resource"):
            reference["compressed_index_url"] = f"{resource_base}/reference-compressed-index"
    tracks = []
    for track in payload["tracks"]:
        public_track = dict(track)
        if track.get("resource"):
            public_track["url"] = f"{resource_base}/{track['resource']}"
        elif track.get("url_template") == "gnomad-region":
            public_track["url"] = (
                f"{router.prefix}/runs/{identifier}/samples/{sample_id}/igv-gnomad"
                "?chr=$CHR&start=$START&end=$END"
            )
        if track.get("index_resource"):
            public_track["index_url"] = f"{resource_base}/{track['index_resource']}"
        tracks.append(public_track)
    return {**payload, "reference": reference, "tracks": tracks}


@router.api_route(
    "/runs/{identifier}/samples/{sample_id}/igv-files/{kind}", methods=["GET", "HEAD"]
)
def sample_igv_file(identifier: str, sample_id: int, kind: str, request: Request):
    entry = _entry(identifier)
    sample = _igv_sample(entry, sample_id)
    try:
        path = igv.resource(entry["record"], sample, kind)
    except igv.IgvResourceError as exc:
        raise HTTPException(status_code=404, detail=str(exc)) from exc
    return _range_response(path, request, kind)


@router.get("/runs/{identifier}/samples/{sample_id}/igv-gnomad")
def sample_igv_gnomad_region(
    identifier: str, sample_id: int, chr: str,
    start: float = Query(ge=0), end: float = Query(ge=1),
):
    entry = _entry(identifier)
    sample = _igv_sample(entry, sample_id)
    if not math.isfinite(start) or not math.isfinite(end):
        raise HTTPException(status_code=422, detail="gnomAD track coordinates must be finite")
    # IGV expands cached windows with fractional coordinates. Convert its zero-based
    # interval outward so the requested bases remain covered by the integer API.
    region_start = max(0, math.floor(start))
    region_end = math.ceil(end)
    if region_end <= region_start or region_end - region_start > 100_000:
        raise HTTPException(status_code=422, detail="gnomAD track windows must span 1-100000 bases")
    try:
        payload, _ = igv.manifest(entry["record"], sample)
        return gnomad_frequency.region_variants(
            payload["reference_build"], chr, region_start + 1, region_end,
        )
    except (gnomad_frequency.GnomadFrequencyError, ValueError) as exc:
        raise HTTPException(status_code=503, detail=str(exc)) from exc


def _igv_sample(entry, sample_id):
    try:
        samples = variant_query.list_samples(_entry_database(entry))
    except (OSError, sqlite3.Error, ValueError) as exc:
        raise HTTPException(status_code=409, detail=str(exc)) from exc
    sample = next((item for item in samples if item["sample_id"] == int(sample_id)), None)
    if sample is None:
        raise HTTPException(status_code=404, detail="Sample not found")
    return sample


def _range_response(path, request, kind):
    size = path.stat().st_size
    range_header = request.headers.get("range", "")
    lowered = path.name.lower()
    if lowered.endswith((".vcf", ".bed", ".fai")):
        content_type = "text/plain; charset=utf-8"
    elif lowered.endswith(".gz"):
        content_type = "application/gzip"
    else:
        content_type = "application/octet-stream"
    headers = {
        "Accept-Ranges": "bytes", "Content-Length": str(size),
        "ETag": f'"{path.stat().st_mtime_ns:x}-{size:x}"',
        "Cache-Control": "private, max-age=0, must-revalidate",
    }
    if request.method == "HEAD":
        return Response(status_code=200, media_type=content_type, headers=headers)
    if not range_header:
        return StreamingResponse(
            _file_chunks(path, 0, max(0, size - 1)), media_type=content_type, headers=headers
        )
    try:
        start, end = _parse_byte_range(range_header, size)
    except ValueError as exc:
        raise HTTPException(
            status_code=416, detail=str(exc), headers={"Content-Range": f"bytes */{size}"}
        ) from exc
    headers.update({
        "Content-Range": f"bytes {start}-{end}/{size}",
        "Content-Length": str(end - start + 1),
    })
    return StreamingResponse(
        _file_chunks(path, start, end), status_code=206, media_type=content_type, headers=headers
    )


def _parse_byte_range(header, size):
    match = re.fullmatch(r"bytes=(\d*)-(\d*)", str(header).strip())
    if not match or size <= 0:
        raise ValueError("Invalid byte range")
    first, last = match.groups()
    if not first and not last:
        raise ValueError("Invalid byte range")
    if first:
        start = int(first)
        end = int(last) if last else size - 1
    else:
        length = int(last)
        if length <= 0:
            raise ValueError("Invalid byte range")
        start, end = max(0, size - length), size - 1
    if start >= size or start < 0 or end < start:
        raise ValueError("Requested byte range is outside the resource")
    return start, min(end, size - 1)


def _file_chunks(path, start, end, chunk_size=1024 * 1024):
    remaining = end - start + 1
    with path.open("rb") as handle:
        handle.seek(start)
        while remaining > 0:
            chunk = handle.read(min(chunk_size, remaining))
            if not chunk:
                break
            remaining -= len(chunk)
            yield chunk


class PreparedGeneFilter(BaseModel):
    genes: list[str] = Field(..., max_items=5000)


@router.post("/runs/{identifier}/samples/{sample_id}/variants/prepared-page")
@router.get("/runs/{identifier}/samples/{sample_id}/variants")
def sample_variants(identifier: str, sample_id: int, cursor: str = "",
                    limit: int = Query(100, ge=1, le=500),
                    gene: str = "", variant_id: int | None = None,
                    genes: str = "", max_af: float | None = None,
                    population_frequency: str = "MAX_AF", include_missing_af: bool = True,
                    consequences: str = "",
                    clinical_significances: str = "", inheritance_candidates: str = "",
                    family_evidence: str = "", family_pattern: str = "",
                    priority_classes: str = "", min_priority: float | None = None,
                    max_priority: float | None = None,
                    filter_mode: str = "all", filter_statuses: str = "", zygosities: str = "",
                    min_depth: float | None = None, min_vaf: float | None = None,
                    min_quality: float | None = None, possible_compound: bool = False,
                    sort_by: str = "priority", sort_direction: str = "", scoring_version: str | None = None,
                    load_all: bool = False, compact: bool = False, prepared: bool = False,
                    gene_filter: PreparedGeneFilter | None = Body(None)):
    entry = _entry(identifier)
    try:
        if isinstance(gene_filter, PreparedGeneFilter):
            genes = gene_filter.genes
            prepared = True
        options = dict(cursor=cursor or None, limit=limit, gene=gene,
            variant_id=variant_id,
            genes=genes, max_af=max_af, population_frequency=population_frequency,
            include_missing_af=include_missing_af,
            consequences=consequences, clinical_significances=clinical_significances,
            inheritance_candidates=inheritance_candidates, family_evidence=family_evidence,
            family_pattern=family_pattern,
            priority_classes=priority_classes, min_priority=min_priority,
            max_priority=max_priority,
            filter_mode=filter_mode,
            filter_statuses=filter_statuses, zygosities=zygosities, min_depth=min_depth,
            min_vaf=min_vaf, min_quality=min_quality, possible_compound=possible_compound,
            sort_by=sort_by, sort_direction=sort_direction, scoring_version=scoring_version,
            load_all=load_all,
        )
        if prepared:
            result, cache_status = sample_variant_view.page(_entry_database(entry), entry.get('record') or {}, identifier, sample_id, options)
            _attach_classification_summaries(entry, sample_id, result['items'])
            result.update(history_id=identifier, sample_id=sample_id)
            return JSONResponse(compact_table(result) if compact else result,
                                headers={'X-Helper-Sample-View': cache_status})
        if load_all and compact:
            return _prepared_sample_table(entry, identifier, sample_id, options)
        result = _build_sample_table(entry, identifier, sample_id, options)
    except variant_query.VariantQueryError as exc:
        raise HTTPException(status_code=404 if "sample not found" in str(exc) else 400, detail=str(exc))
    except (OSError, sqlite3.Error, ValueError) as exc:
        raise HTTPException(status_code=409, detail=str(exc))
    if compact:
        return JSONResponse(compact_table(result))
    return result


def _build_sample_table(entry, identifier, sample_id, options):
    result = variant_query.list_variants(_entry_database(entry), sample_id, record=entry.get('record'), **options)
    _attach_classification_summaries(entry, sample_id, result['items'])
    result.update(history_id=identifier, sample_id=sample_id)
    return result


def _prepared_sample_table(entry, identifier, sample_id, options):
    def build():
        result = _build_sample_table(entry, identifier, sample_id, options)
        return JSONResponse(compact_table(result)).body, result.get('clinvar_status') != 'ERROR'
    body, cache_status = sample_table_cache.get_or_build(_entry_database(entry), entry.get('record') or {},
        identifier, sample_id, options, build)
    return Response(body, media_type='application/json', headers={'X-Helper-Sample-Cache': cache_status})


def prepare_run_sample_tables(database, record, state, checkpoint, stopping):
    """Finish the browser's default table before declaring a new run ready."""
    with variant_store.connect(database) as db:
        samples = [row[0] for row in db.execute('SELECT id FROM samples ORDER BY id')]
    paged = sample_variant_view.page_mode_samples(variant_query.list_samples(database))
    state['phase'] = 'TABLES'
    progress = state.setdefault('table_preparation', {})
    progress.update(status='running', attempted=0, total=len(samples), last_sample_id=None)
    checkpoint()
    entry = dict(database=database, record=record)
    for sample_id in samples:
        if stopping():
            progress['status'] = 'interrupted'
            checkpoint()
            return
        if sample_id in paged:
            sample_variant_view.page(database, record, record['id'], sample_id, dict(limit=1))
        else:
            _prepared_sample_table(entry, record['id'], sample_id, dict(limit=200, load_all=True))
        progress['attempted'] += 1
        progress['last_sample_id'] = sample_id
        checkpoint()
    progress['status'] = 'complete'
    checkpoint()


def _attach_classification_summaries(entry, sample_id, items):
    """Read saved heads and refresh automatic frequencies without molecular work."""
    for item in items:
        item["acmg_classifications"] = []
    run_dir = entry.get("record", {}).get("run_dir")
    if not items or not run_dir or not acmg_classification_store.path(run_dir).is_file():
        return
    with variant_store.connect(_entry_database(entry)) as db:
        sample = db.execute("SELECT sample_key FROM samples WHERE id=?", (sample_id,)).fetchone()
    if sample is None:
        return
    identities = []
    for item in items:
        build = item["reference_build"]
        assembly = {"hg19": "GRCh37", "hg38": "GRCh38", "grch37": "GRCh37", "grch38": "GRCh38"}.get(build.lower(), build)
        identities.append(dict(sample=sample["sample_key"], assembly=assembly,
            chromosome=primary_chromosome(item["chromosome"]), position=item["position"],
            reference=item["reference"], alternate=item["alternate"]))
    summaries = acmg_classification_store.batch_summaries(run_dir, identities)
    variant_ids = {acmg_classification_store.variant_key(identity): item["variant_id"]
                   for item, identity in zip(items, identities) if "variant_id" in item}
    if variant_ids:
        automatic = acmg_automatic_store.batch_summaries(run_dir, identities, _entry_database(entry), variant_ids, entry.get("record"))
        for key, records in automatic.items():
            manual = summaries.setdefault(key, [])
            assessed = {tuple(json.dumps(record["identity"][field], sort_keys=True) for field in ("gene", "disease", "transcript", "inheritance"))
                        for record in manual}
            manual.extend(record for record in records if tuple(json.dumps(record["identity"][field], sort_keys=True)
                          for field in ("gene", "disease", "transcript", "inheritance")) not in assessed)
    labels = gene_phenotype.classification_labels(
        record["identity"] for records in summaries.values() for record in records)
    for item, identity in zip(items, identities):
        item["acmg_classifications"] = summaries.get(acmg_classification_store.variant_key(identity), [])
        for record in item["acmg_classifications"]:
            record.update(labels.get((record["identity"]["gene"], record["identity"]["disease"]), {}))


@router.post("/runs/{identifier}/samples/{sample_id}/priority-evidence")
def prepare_sample_priority_evidence(identifier: str, sample_id: int,
                                     after_variant_id: int = Query(0, ge=0),
                                     limit: int = Query(50, ge=1, le=100)):
    entry = _entry(identifier)
    try:
        database = _entry_database(entry)
        result = gnomad_enrichment.prepare_sample(
            database, sample_id, after_variant_id=after_variant_id,
            limit=limit, record=entry.get("record"), prepare_gene_context=after_variant_id == 0,
        )
        return result
    except (OSError, sqlite3.Error, ValueError) as exc:
        raise HTTPException(status_code=404 if "sample not found" in str(exc) else 409,
                            detail=str(exc))


@router.get("/runs/{identifier}/samples/{sample_id}/filter-options")
def sample_variant_filter_options(identifier: str, sample_id: int):
    entry = _entry(identifier)
    try:
        return variant_query.variant_filter_options(_entry_database(entry), sample_id)
    except variant_query.VariantQueryError as exc:
        raise HTTPException(status_code=404, detail=str(exc))
    except (OSError, sqlite3.Error, ValueError) as exc:
        raise HTTPException(status_code=409, detail=str(exc))


@router.get("/runs/{identifier}/samples/{sample_id}/variants/{variant_id}")
def sample_variant_detail(identifier: str, sample_id: int, variant_id: int,
                          refresh_clinvar: bool = False,
                          submissions_limit: int = 100, submissions_offset: int = 0,
                          scoring_version: str | None = None, compact: bool = False,
                          request: Request = None, response: Response = None):
    entry = _entry(identifier)
    if not 1 <= submissions_limit <= 10000 or submissions_offset < 0:
        raise HTTPException(status_code=400, detail="Invalid ClinVar submission page")
    etag = None
    if request is not None and not refresh_clinvar:
        from helper_next.core.variant_detail_cache import detail_etag
        identity = _sample_variant_identity(entry, sample_id, variant_id)
        try:
            etag = detail_etag(_entry_database(entry), entry.get("record"), identity, sample_id, variant_id,
                               compact=compact, submissions_limit=submissions_limit,
                               submissions_offset=submissions_offset, scoring_version=scoring_version)
        except (OSError, ValueError, TypeError):
            pass
        validators = [value.strip().removeprefix("W/") for value in request.headers.get("if-none-match", "").split(",")]
        if etag and etag.removeprefix("W/") in validators:
            return Response(status_code=304, headers={"ETag": etag, "Cache-Control": "private, no-cache"})
    with LocalEvidence() as source:
        detail = _sample_variant_detail(entry, sample_id, variant_id, source,
                                       refresh_clinvar, submissions_limit, submissions_offset, scoring_version)
    if etag and response is not None and detail["clinvar_evidence"].get("matching_status") != "ERROR":
        try:
            after = detail_etag(_entry_database(entry), entry.get("record"), identity, sample_id, variant_id,
                                compact=compact, submissions_limit=submissions_limit,
                                submissions_offset=submissions_offset, scoring_version=scoring_version)
            if after == etag and detail.get("clingen_vcep_evidence", {}).get("matching_status") != "ERROR":
                response.headers["ETag"] = etag
        except (OSError, ValueError, TypeError):
            pass
    if response is not None:
        response.headers["Cache-Control"] = "private, no-cache"
    if compact:
        from helper_variants.detail_transport import compact_detail
        return compact_detail(detail)
    return detail


def _sample_variant_identity(entry, sample_id, variant_id):
    try:
        identity = variant_query.variant_identity(_entry_database(entry), sample_id, variant_id)
    except variant_query.VariantQueryError as exc:
        raise HTTPException(status_code=404, detail=str(exc))
    except (OSError, sqlite3.Error, ValueError) as exc:
        raise HTTPException(status_code=409, detail=str(exc))
    if identity is None:
        raise HTTPException(status_code=404, detail="Variant not found for this sample")
    return identity


@router.get("/runs/{identifier}/samples/{sample_id}/variants/{variant_id}/clinvar-submissions")
def sample_variant_submissions(identifier: str, sample_id: int, variant_id: int,
                               limit: int = Query(100, ge=1, le=10000),
                               offset: int = Query(0, ge=0)):
    entry = _entry(identifier)
    try:
        evidence = variant_query.variant_submissions(_entry_database(entry), sample_id, variant_id,
                                                     record=entry.get("record"), limit=limit, offset=offset)
    except variant_query.VariantQueryError as exc:
        raise HTTPException(status_code=404, detail=str(exc))
    except (OSError, sqlite3.Error, ValueError) as exc:
        raise HTTPException(status_code=409, detail=str(exc))
    if evidence is None:
        raise HTTPException(status_code=404, detail="Variant not found for this sample")
    return evidence


def _sample_variant_detail(entry, sample_id, variant_id, source, refresh_clinvar,
                           submissions_limit, submissions_offset, scoring_version=None):
    try:
        database = _entry_database(entry)
        detail = variant_query.variant_detail(
            database, sample_id, variant_id,
            record=entry.get("record"), clinvar_session=source,
            submissions_limit=submissions_limit, submissions_offset=submissions_offset,
        )
    except variant_query.VariantQueryError as exc:
        raise HTTPException(status_code=404, detail=str(exc))
    except (OSError, sqlite3.Error, ValueError) as exc:
        raise HTTPException(status_code=409, detail=str(exc))
    if detail is None:
        raise HTTPException(status_code=404, detail="Variant not found for this sample")
    if refresh_clinvar:
        detail["clinvar_refresh"] = {
            "status": "NOT_APPLICABLE",
            "message": "ClinVar Local uses the installed snapshot; update the local dataset to refresh ClinVar.",
        }
    detail.setdefault("database_ids", {})["clinvar"] = []
    priority = None
    try:
        if not refresh_clinvar and detail["clinvar_evidence"].get("matching_status") != "ERROR":
            priority = sample_variant_view.cached_priority(database, entry.get('record') or {}, sample_id, variant_id,
                                                          scoring_version, detail["clinvar_evidence"].get("snapshot_id"))
        if priority is None:
            priority_page = variant_query.list_variants(
                database, sample_id, variant_id=variant_id, limit=1,
                record=entry.get("record"), clinvar_session=source,
                scoring_version=scoring_version,
            )
            if priority_page["items"]:
                priority = priority_page["items"][0]["priority"]
    except variant_query.VariantQueryError as exc:
        raise HTTPException(status_code=404 if "sample not found" in str(exc) else 400, detail=str(exc))
    except (OSError, sqlite3.Error, ValueError) as exc:
        raise HTTPException(status_code=409, detail=str(exc))
    if priority is not None:
        detail["priority"] = apply_clinvar_evidence(priority, detail["clinvar_evidence"])
        detail["priority"]["clinvar_snapshot_id"] = detail["clinvar_evidence"].get("snapshot_id")
        detail["priority"]["clinvar_matching_status"] = detail["clinvar_evidence"].get("matching_status")
    _include_clinvar_identifiers(detail)
    # Browsing verifies the allele locally without scanning the entire FASTA.
    from helper_next.core.biological_identity import allele_refs
    detail["allele_identity"] = allele_refs(
        detail["reference_build"], detail["chromosome"], detail["position"],
        detail["reference"], detail["alternate"], record=entry.get("record"), checksum_reference=False,
    )[0]
    # This existing detail route coordinates external source facts separately
    # from priority and the independent interpretation context/ACMG inputs.
    from helper_next.core.acmg_sources import SourceManager
    from helper_variants.clingen_vcep_adapter import variant_context
    detail["clingen_vcep_evidence"] = SourceManager().vcep_batch(
        [variant_context(detail)], record=entry.get("record"), checksum_reference=False,
    )[0]
    detail["interpretation_context"] = acmg_context.build(detail)
    from helper_next.core.acmg_population_automatic import PopulationReader
    assembly = {"hg19": "GRCh37", "hg38": "GRCh38", "grch37": "GRCh37", "grch38": "GRCh38"}.get(
        detail["reference_build"].lower(), detail["reference_build"])
    population_revision = PopulationReader().view_revision(dict(assembly=assembly,
        chromosome=primary_chromosome(detail["chromosome"]), position=detail["position"],
        reference=detail["reference"], alternate=detail["alternate"]))
    detail["acmg_revision"] = [acmg_automatic_store.source_revision(detail["reference_build"], entry.get("record"),
        [annotation["gene"] for annotation in detail["annotations"] if annotation.get("gene")]),
        acmg_automatic_store.user_revision((entry.get("record") or {}).get("run_dir")), population_revision]
    return detail


def _include_clinvar_identifiers(detail):
    """Expose exact ClinVar Variation/VCV identifiers in the common identifier block."""
    database_ids = detail.setdefault("database_ids", {})
    existing = list(database_ids.get("clinvar") or [])
    evidence = detail.get("clinvar_evidence") or {}
    candidates = existing + list(evidence.get("identifiers") or [])
    seen = set()
    identifiers = []
    for candidate in candidates:
        identifier = str(candidate or "").strip()
        folded = identifier.casefold()
        if not identifier or folded in seen:
            continue
        seen.add(folded)
        identifiers.append(identifier)
    database_ids["clinvar"] = identifiers


@router.get("/runs/{identifier}/samples/{sample_id}/variants/{variant_id}/liftover")
def sample_variant_liftover(identifier: str, sample_id: int, variant_id: int):
    entry = _entry(identifier)
    detail = _sample_variant_identity(entry, sample_id, variant_id)
    return liftover.project_variant(
        detail["reference_build"], detail["chromosome"], detail["position"],
        detail["reference"], detail["alternate"],
    )


@router.get("/runs/{identifier}/samples/{sample_id}/variants/{variant_id}/gnomad-frequency")
def sample_variant_gnomad_frequency(identifier: str, sample_id: int, variant_id: int):
    """Retrieve gnomAD v4 for submitted/projected alleles without local FASTA checks."""
    entry = _entry(identifier)
    detail = _sample_variant_identity(entry, sample_id, variant_id)
    return gnomad_frequency.lookup_variant(
        detail["reference_build"], detail["chromosome"], detail["position"],
        detail["reference"], detail["alternate"],
        record=entry.get("record"),
        metadata=detail.get("metadata"),
    )


@router.get("/runs/{identifier}/gnomad-enrichment")
def run_gnomad_enrichment_status(identifier: str):
    return gnomad_enrichment.status(_entry_database(_entry(identifier)))


@router.post("/runs/{identifier}/gnomad-enrichment", status_code=202)
def run_gnomad_enrichment_start(identifier: str, background_tasks: BackgroundTasks):
    entry = _entry(identifier)
    database = _entry_database(entry)
    if not gnomad_enrichment.begin(database):
        raise HTTPException(status_code=409, detail="gnomAD enrichment is already running")
    background_tasks.add_task(_enrich_gnomad_in_background, database, entry.get("record") or {})
    return {"status": "running", "release": gnomad_frequency.FREQUENCY_RELEASE}


def _enrich_gnomad_in_background(database, record):
    try:
        gnomad_enrichment.enrich_run(record, database=database)
    finally:
        gnomad_enrichment.finish(database)


def _historical_carrier_indexes(current_record):
    seen = {_physical_run_key(current_record)}
    for record in history.list_runs():
        physical_key = _physical_run_key(record)
        if physical_key in seen:
            continue
        seen.add(physical_key)
        database = variant_indexer.index_path(record["run_dir"])
        if database.is_file():
            yield record, database


@router.post("/runs/{identifier}/samples/{sample_id}/carrier-counts")
def sample_carrier_counts(identifier: str, sample_id: int, request: CarrierCountsRequest):
    entry = _entry(identifier)
    database = _entry_database(entry)
    try:
        alleles = variant_query.sample_variant_alleles(database, sample_id, request.variant_ids)
        same_run = variant_query.variant_carriers_batch(database, alleles)
    except variant_query.VariantQueryError as exc:
        raise HTTPException(status_code=404, detail=str(exc))
    except (OSError, sqlite3.Error, ValueError) as exc:
        raise HTTPException(status_code=409, detail=str(exc))

    def empty_counts():
        return dict(total=0, heterozygous=0, homozygous=0, other=0)

    def add_carriers(counts, carriers):
        counts["total"] += len(carriers)
        for carrier in carriers:
            counts[carrier["zygosity"]] += 1

    counts = {variant_id: {"same_run": empty_counts(), "historical": empty_counts()}
              for variant_id in alleles}
    for variant_id, carriers in same_run.items():
        other_samples = [carrier for carrier in carriers if carrier["sample_id"] != sample_id]
        add_carriers(counts[variant_id]["same_run"], other_samples)
    skipped = 0
    if alleles:
        for _, other_database in _historical_carrier_indexes(entry["record"]):
            try:
                historical = variant_query.variant_carriers_batch(other_database, alleles)
            except (OSError, sqlite3.Error, ValueError):
                skipped += 1
                continue
            for variant_id, carriers in historical.items():
                add_carriers(counts[variant_id]["historical"], carriers)
    return {"counts": counts, "skipped": skipped}


@router.get("/runs/{identifier}/samples/{sample_id}/variants/{variant_id}/carriers")
def sample_variant_carriers(identifier: str, sample_id: int, variant_id: int):
    entry = _entry(identifier)
    try:
        database = _entry_database(entry)
        detail = _sample_variant_identity(entry, sample_id, variant_id)
        allele = (
            detail["reference_build"], detail["chromosome"], detail["position"],
            detail["reference"], detail["alternate"],
        )
        same_run = variant_query.variant_carriers(database, *allele)
    except HTTPException:
        raise
    except variant_query.VariantQueryError as exc:
        raise HTTPException(status_code=404, detail=str(exc))
    except (OSError, sqlite3.Error, ValueError) as exc:
        raise HTTPException(status_code=409, detail=str(exc))

    historical = []
    skipped = []
    for record, other_database in _historical_carrier_indexes(entry["record"]):
        try:
            carriers = variant_query.variant_carriers(other_database, *allele)
        except (OSError, sqlite3.Error, ValueError) as exc:
            skipped.append({"history_id": record["id"], "error": str(exc)})
            continue
        for carrier in carriers:
            carrier.update({
                "history_id": record["id"], "run_id": record.get("run_id", ""),
                "created_at": record.get("started_at") or record.get("created_at", ""),
            })
            historical.append(carrier)
    historical.sort(key=lambda item: (item["created_at"], item["run_id"]), reverse=True)
    return {
        "history_id": identifier, "sample_id": sample_id, "variant_id": variant_id,
        "same_run": same_run, "historical": historical, "skipped": skipped,
    }


@router.post("/runs/{identifier}/index", status_code=202)
def start_variant_index(identifier: str, background_tasks: BackgroundTasks):
    record = _record(identifier)
    physical_key = _physical_run_key(record)
    try:
        artifacts = variant_indexer.discover_run_vcfs(record["run_dir"])
    except (OSError, ValueError) as exc:
        raise HTTPException(status_code=409, detail=str(exc))
    if not artifacts:
        raise HTTPException(status_code=409, detail="No VCF artifacts found in known result directories")
    with _active_lock:
        if physical_key in _active:
            raise HTTPException(status_code=409, detail="Variant indexing is already running")
        _active.add(physical_key)
    background_tasks.add_task(_index_in_background, identifier, physical_key, record)
    return {
        "status": "indexing", "history_id": identifier,
        "run_id": record.get("run_id", ""),
        "database": str(variant_indexer.index_path(record["run_dir"])),
        "artifacts": len(artifacts),
    }


def _index_in_background(identifier, physical_key, record):
    try:
        variant_indexer.index_run(record)
        run_evidence.schedule(variant_indexer.index_path(record['run_dir']), record, run_evidence.launch)
    except Exception:
        logging.getLogger(__name__).exception("Cannot index variants for analysis %s", identifier)
    finally:
        with _active_lock:
            _active.discard(physical_key)
