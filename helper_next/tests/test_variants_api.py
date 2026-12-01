import asyncio
import json
from fastapi import HTTPException
from pathlib import Path
import pytest
from starlette.requests import Request

from helper_next.api import variants
from helper_next.api import samplesheet
from helper_next.api.app import create_app
from helper_next.core import analysis_history as history
from helper_variants import clinvar
from helper_variants import gene_phenotype
from helper_variants import gnomad_frequency
from helper_variants import indexer as variant_indexer
from helper_variants import liftover
from helper_variants import store
from helper_prioritization import RULESET_VERSION


class CapturingBackgroundTasks:
    def __init__(self):
        self.task = None
        self.args = None

    def add_task(self, task, *args):
        self.task = task
        self.args = args


@pytest.fixture(autouse=True)
def isolate_run_preparation_sources(monkeypatch):
    # Indexing now prepares run evidence. API contract tests do not use live
    # sources; complete acquisition is covered by test_run_priority_preparation.
    monkeypatch.setenv('HELPER_LIFTOVER_OFFLINE', '1')
    variants.run_evidence.resume()
    monkeypatch.setattr(variants.run_evidence, 'launch', lambda function, *args: function(*args))
    monkeypatch.setattr(gene_phenotype, 'prepare_priority_contexts', lambda: {'status': 'ready', 'stale': False})
    def unavailable(*args, **kwargs):
        raise gnomad_frequency.GnomadFrequencyError('No live sources in API contract tests')
    monkeypatch.setattr(gnomad_frequency, '_request_graphql', unavailable)


def archived_run(tmp_path, run_name="RUN-API", position=10):
    run_dir = tmp_path / run_name
    annotation = run_dir / "results" / "ANNOTATION"
    annotation.mkdir(parents=True)
    (annotation / "S1.annotated.vcf").write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
        "1\t{}\t.\tA\tG\t50\tPASS\t.\tGT:DP\t0/1:30\n".format(position)
    )
    return history.create({
        "run_id": run_name, "run_dir": str(run_dir), "status": "completed",
        "samples": [{
            "sample_name": "S1", "sample_id": "FAM-01", "analysis_id": "FAM-01",
            "analysis_type": "family", "relationship": "proband", "role": "proband",
            "sex": "female", "father": "FATHER", "mother": "MOTHER",
            "affected": "affected", "specimen_type": "blood",
        }],
        "request": {"gene_panel_design": "Panel A", "pipeline_path": "/pipelines/PIPE-1.pipeline"},
        "pipeline_config": {
            "id": "PIPE-1", "workflow": ["alignment"],
            "resolved_tools": {"alignment": {
                "fastq_alignment": {"tool": "BWA", "version": "0.7.17"},
                "samtools": {"tool": "SAMTOOLS", "version": "1.20"},
            }},
        },
        "tools_config": {"BWA": {"version": "0.7.17"}, "SAMTOOLS": {"version": "1.20"}},
        "run_config": {"reference_version": "GRCh38"},
    })


def test_variant_routes_are_registered():
    paths = {route.path for route in create_app().routes}
    assert "/api/variants/runs" in paths
    assert "/api/variants/runs/{identifier}/index" in paths
    assert "/api/variants/runs/{identifier}/index-status" in paths
    assert "/api/variants/runs/{identifier}/samples" in paths
    assert "/api/variants/runs/{identifier}/tools" in paths
    assert "/api/variants/runs/{identifier}/samples/{sample_id}/variants" in paths
    assert "/api/variants/runs/{identifier}/samples/{sample_id}/variants/{variant_id}" in paths
    assert "/api/variants/runs/{identifier}/samples/{sample_id}/variants/{variant_id}/liftover" in paths
    assert "/api/variants/runs/{identifier}/samples/{sample_id}/variants/{variant_id}/gnomad-frequency" in paths
    assert "/api/variants/runs/{identifier}/samples/{sample_id}/variants/{variant_id}/carriers" in paths
    assert "/api/variants/runs/{identifier}/samples/{sample_id}/igv-manifest" in paths
    assert "/api/variants/runs/{identifier}/samples/{sample_id}/igv-files/{kind}" in paths
    assert "/api/variants/runs/{identifier}/samples/{sample_id}/igv-gnomad" in paths
    assert "/api/variants/archived-runs" in paths
    assert "/api/variants/knowledge/gene-phenotypes/{gene}" in paths
    assert "/api/variants/knowledge/gene-phenotypes/refresh" in paths
    assert "/api/variants/knowledge/gene-panels" in paths
    assert "/api/variants/knowledge/gene-panels/sync" in paths
    assert "/api/variants/knowledge/gene-panels/{source}/{identifier}" in paths
    assert "/api/variants/knowledge/sources" in paths


def test_source_registry_route_delegates_to_registry(monkeypatch):
    expected = {"schema_version": "1", "sources": [{"id": "clinvar"}]}
    monkeypatch.setattr(variants.source_registry, "catalog", lambda: expected)

    assert variants.knowledge_sources() == expected


def test_missing_gene_phenotype_cache_is_refreshed_in_background(monkeypatch):
    background = CapturingBackgroundTasks()
    monkeypatch.setattr(gene_phenotype, "query_gene", lambda gene, hgnc: {
        "gene": gene, "hgnc_id": hgnc, "associations": [],
        "cache": {"status": "missing", "refreshing": False},
    })
    monkeypatch.setattr(gene_phenotype, "begin_refresh", lambda: True)

    result = variants.gene_phenotypes("SKI", background, "HGNC:10896")

    assert result["cache"]["refreshing"] is True
    assert background.task is variants._refresh_gene_phenotype_cache


def test_missing_gnomad_constraint_is_refreshed_in_background(monkeypatch):
    background = CapturingBackgroundTasks()
    monkeypatch.setattr(gene_phenotype, "query_gene", lambda gene, hgnc: {
        "gene": gene, "hgnc_id": hgnc, "associations": [],
        "gene_constraint": {"status": "missing", "refreshing": False},
        "cache": {"status": "ready", "stale": False},
    })
    monkeypatch.setattr(gene_phenotype, "begin_constraint_refresh", lambda gene: True)

    result = variants.gene_phenotypes("SKI", background, "HGNC:10896")

    assert result["gene_constraint"]["refreshing"] is True
    assert background.task is variants._refresh_gene_constraint
    assert background.args == ("SKI",)


def test_unavailable_gnomad_constraint_is_not_retried(monkeypatch):
    background = CapturingBackgroundTasks()
    monkeypatch.setattr(gene_phenotype, "query_gene", lambda gene, hgnc: {
        "gene": gene, "hgnc_id": hgnc, "associations": [],
        "gene_constraint": {"status": "unavailable", "stale": False, "refreshing": False},
        "cache": {"status": "ready", "stale": False},
    })
    monkeypatch.setattr(
        gene_phenotype, "begin_constraint_refresh",
        lambda gene: (_ for _ in ()).throw(AssertionError("must not refresh")),
    )

    result = variants.gene_phenotypes("AC130469.2", background, "")

    assert result["gene_constraint"]["status"] == "unavailable"
    assert background.task is None


def test_add_archived_run_links_multiple_selected_vcfs_and_indexes_them(tmp_path):
    sources = []
    for sample, position in (("OLD-1", 42), ("OLD-2", 43)):
        source = tmp_path / "{}.vep.vcf".format(sample)
        source.write_text(
            "##fileformat=VCFv4.2\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{}\n"
            "1\t{}\t.\tA\tG\t60\tPASS\t.\tGT:DP\t0/1:31\n".format(sample, position)
        )
        sources.append(str(source))
    picker_id = "archived-run-picker"
    samplesheet.save_picker_selection(
        picker_id, samplesheet.PickerSelectionRequest(files=sources)
    )
    background = CapturingBackgroundTasks()

    response = variants.add_archived_variant_run(
        variants.ArchivedRunRequest(
            picker_id=picker_id, name="Old run", reference_build="GRCh37", panel="Panel A"
        ),
        background,
    )
    assert response["status"] == "indexing"
    assert response["artifacts"] == 2
    record = history.get(response["history_id"])
    assert record["status"] == "imported"
    assert all(Path(item["linked_path"]).is_symlink() for item in record["variant_sources"])

    background.task(*background.args)
    assert variants.variant_index_status(record["id"])["status"] == "complete"
    sample_names = {
        item["display_name"] for item in variants.variant_samples(record["id"])["samples"]
    }
    assert sample_names == {"OLD-1", "OLD-2"}


def test_api_indexes_only_a_run_resolved_from_history(tmp_path, monkeypatch):
    record = archived_run(tmp_path)
    background = CapturingBackgroundTasks()

    response = variants.start_variant_index(record["id"], background)
    assert response["status"] == "indexing"
    assert response["artifacts"] == 1
    background.task(*background.args)
    monkeypatch.setattr(clinvar, "lookup_variant", lambda *args, **kwargs: {
        "status": "not_found", "classifications": [], "review_statuses": [],
        "classification_breakdown": [],
    })

    status = variants.variant_index_status(record["id"])
    assert status["status"] == "complete"
    assert status["run_id"] == "RUN-API"
    assert status["sources"][0]["records_processed"] == 1
    assert variant_indexer.index_path(record["run_dir"]).is_file()

    run_list = variants.indexed_variant_runs()
    assert run_list["runs"][0]["summary"]["variant_count"] == 1
    samples = variants.variant_samples(record["id"])
    assert samples["run"] == {
        "history_id": record["id"], "run_id": "RUN-API", "status": "completed",
        "created_at": record["created_at"], "reference_build": "GRCh38",
        "panel": "Panel A", "pipeline": "PIPE-1", "sample_count": 1,
    }
    assert samples["samples"][0]["metadata"]["analysis_id"] == "FAM-01"
    sample_id = samples["samples"][0]["sample_id"]
    page = variants.sample_variants(record["id"], sample_id, limit=100)
    assert len(page["items"]) == 1
    assert page["items"][0]["priority"]["ruleset"] == RULESET_VERSION
    assert len(page["items"][0]["priority"]["components"]) == 6
    detail = variants.sample_variant_detail(
        record["id"], sample_id, page["items"][0]["variant_id"]
    )
    assert detail["calls"][0]["depth"] == 30

    tools = variants.variant_run_tools(record["id"])
    assert tools["pipeline"] == "PIPE-1"
    assert [(tool["name"], tool["version"]) for tool in tools["tools"]] == [
        ("BWA", "0.7.17"), ("SAMTOOLS", "1.20"),
    ]


def test_igv_manifest_and_file_endpoint_support_byte_ranges(tmp_path, monkeypatch):
    record = archived_run(tmp_path, run_name="RUN-IGV")
    alignment = Path(record["run_dir"]) / "results" / "PREPROCESSING" / "S1.preprocessed.bam"
    alignment.parent.mkdir(parents=True)
    alignment.write_bytes(b"0123456789")
    Path(str(alignment) + ".bai").write_bytes(b"index")
    target = tmp_path / "targets.bed"
    target.write_text("1\t0\t20\n")
    history.update(record["id"], panel_design={"assets": {"target_bed": str(target)}})
    background = CapturingBackgroundTasks()
    variants.start_variant_index(record["id"], background)
    background.task(*background.args)
    sample_id = variants.variant_samples(record["id"])["samples"][0]["sample_id"]
    manifest = variants.sample_igv_manifest(record["id"], sample_id)
    assert manifest["tracks"][0]["url"].endswith("/igv-files/alignment")
    target_track = next(track for track in manifest["tracks"] if track["id"] == "panel-targets")
    assert target_track["type"] == "annotation"
    assert target_track["url"].endswith("/igv-files/targets")
    assert "index_url" not in target_track
    gnomad_track = next(track for track in manifest["tracks"] if track["id"] == "gnomad-regional")
    assert "igv-gnomad?chr=$CHR&start=$START&end=$END" in gnomad_track["url"]
    assert str(tmp_path) not in str(manifest)

    monkeypatch.setattr(
        variants.gnomad_frequency, "region_variants",
        lambda build, chromosome, start, end: [{
            "chr": chromosome, "start": start - 1, "end": end,
        }],
    )
    assert variants.sample_igv_gnomad_region(
        record["id"], sample_id, chr="chr1", start=99, end=120,
    ) == [{"chr": "chr1", "start": 99, "end": 120}]
    assert variants.sample_igv_gnomad_region(
        record["id"], sample_id, chr="chr2", start=189912858.65, end=189915306.35,
    ) == [{"chr": "chr2", "start": 189912858, "end": 189915307}]

    request = Request({
        "type": "http", "method": "GET", "path": "/", "query_string": b"",
        "headers": [(b"range", b"bytes=2-5")],
        "client": ("test", 1), "server": ("test", 80), "scheme": "http",
    })
    response = variants.sample_igv_file(
        record["id"], sample_id, "alignment", request
    )

    assert response.status_code == 206
    async def body():
        return b"".join([chunk async for chunk in response.body_iterator])
    assert asyncio.run(body()) == b"2345"
    assert response.headers["accept-ranges"] == "bytes"
    assert response.headers["content-range"] == "bytes 2-5/10"


@pytest.mark.parametrize(
    ("header", "size", "expected"),
    (("bytes=0-3", 10, (0, 3)), ("bytes=7-", 10, (7, 9)), ("bytes=-4", 10, (6, 9))),
)
def test_igv_byte_range_parser(header, size, expected):
    assert variants._parse_byte_range(header, size) == expected


@pytest.mark.parametrize("header", ("bytes=", "bytes=20-30", "items=0-2", "bytes=5-2"))
def test_igv_byte_range_parser_rejects_invalid_ranges(header):
    with pytest.raises(ValueError):
        variants._parse_byte_range(header, 10)


def test_api_rejects_unknown_history_identifier():
    with pytest.raises(HTTPException) as error:
        variants.variant_index_status("unknown")
    assert error.value.status_code == 404


def local_index(tmp_path, monkeypatch, label=None):
    from test_clinvar_integration import install, at
    from test_variant_query import query_store
    path, sample, _ = query_store(tmp_path)
    if label is not None:
        install(tmp_path, monkeypatch, [at(1, ClinicalSignificance=label)])
    monkeypatch.setattr(variants, "_entry", lambda identifier: {"database": path})
    monkeypatch.setattr(variants, "_entry_database", lambda entry: path)
    monkeypatch.setattr(clinvar, "_request", lambda *args: pytest.fail("unexpected ClinVar HTTP"))
    return sample


def test_variant_detail_enriches_incomplete_vep_clinvar_evidence(tmp_path, monkeypatch):
    sample = local_index(tmp_path, monkeypatch, "Benign/Likely benign")
    result = variants.sample_variant_detail("RUN", sample, 1)
    assert result["clinvar_evidence"]["classifications"] == ["Benign/Likely benign"]
    assert result["clinvar_evidence"]["review_statuses"][0]["stars"] == 2
    assert result["clinvar_evidence"]["matching_status"] == "FOUND"
    assert result["database_ids"]["clinvar"] == ["2"]
    assert "Pathogenic" in result["vcf_clinvar_evidence"]["classifications"]


def test_variant_detail_priority_uses_local_clinvar_not_vcf_classification(tmp_path, monkeypatch):
    sample = local_index(tmp_path, monkeypatch, "Likely benign")
    result = variants.sample_variant_detail("RUN", sample, 1)
    component = next(c for c in result["priority"]["components"] if c["key"] == "clinvar")
    assert result["clinvar_evidence"]["classifications"] == ["Likely benign"]
    assert component["score"] == -20
    assert "B/LB evidence" in component["reason"]
    assert result["priority"]["clinvar_snapshot_id"] == result["clinvar_evidence"]["snapshot_id"]
    assert sum(c["key"] == "clinvar" for c in result["priority"]["components"]) == 1


def test_variant_detail_uses_only_local_clinvar_ids(tmp_path, monkeypatch):
    sample = local_index(tmp_path, monkeypatch, "Pathogenic")
    result = variants.sample_variant_detail("RUN", sample, 1)
    assert result["database_ids"]["clinvar"] == ["2"]
    assert result["vcf_clinvar_evidence"]["identifiers"] == ["456", "VCV000000456.2"]
    assert result["clinvar_evidence"]["classifications"] == ["Pathogenic"]


def test_variant_detail_does_not_fall_back_to_vcf_clinvar_when_local_lookup_fails(tmp_path, monkeypatch):
    sample = local_index(tmp_path, monkeypatch)
    result = variants.sample_variant_detail("RUN", sample, 1)
    assert result["database_ids"]["clinvar"] == []
    assert result["clinvar_evidence"]["matching_status"] == "ERROR"
    assert result["clinvar_evidence"]["classifications"] == []
    assert result["vcf_clinvar_evidence"]["classifications"]


def test_repeated_detail_reuses_cache_and_list_has_same_revision(tmp_path, monkeypatch):
    record = archived_run(tmp_path)
    path = Path(record["run_dir"]) / "results/ANNOTATION/S1.annotated.vcf"
    path.write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n"
        "1\t10\t.\tA\tG,T\t50\tPASS\t.\tGT:DP\t1/2:30\t0/2:30\n"
    )
    variant_indexer.index_run(record)
    from test_clinvar_integration import install, at
    install(tmp_path, monkeypatch, [at(10, ClinicalSignificance="Likely pathogenic")])
    calls = []

    def request(*args):
        calls.append(args)
        pytest.fail("Unexpected ClinVar HTTP")

    monkeypatch.setattr(clinvar, "_request", request)
    monkeypatch.setattr(gnomad_frequency, "_request_graphql", lambda *args: pytest.fail("unexpected gnomAD HTTP"))
    page = variants.sample_variants(record["id"], 1, limit=100)
    assert calls == []  # An unqueried variant list does not do HTTP.
    ids = {item["alternate"]: item["variant_id"] for item in page["items"]}
    # The legacy query parameter is accepted but cannot start a remote refresh.
    for _ in range(5):
        variants.sample_variant_detail(record["id"], 1, ids["G"], refresh_clinvar=True)
    assert calls == []
    calls.clear()
    for _ in range(5):
        detail = variants.sample_variant_detail(record["id"], 1, ids["G"])
        assert detail["clinvar_evidence"]["availability"] == "AVAILABLE"
        assert detail["clinvar_evidence"]["source"] == "ClinVar Local"
        assert detail["allele_identity"]["allele_ref"].startswith("ga2:")
    assert calls == []
    page = variants.sample_variants(record["id"], 1, limit=100)
    item = next(item for item in page["items"] if item["alternate"] == "G")
    for key, value in item["clinvar_evidence"].items():
        assert detail["clinvar_evidence"][key] == value
    assert item["priority"] == detail["priority"]
    # The second ALT and a different carrier cannot inherit G's assertion.
    other = variants.sample_variant_detail(record["id"], 1, ids["T"])
    assert other["clinvar_evidence"]["availability"] == "NOT_FOUND"
    assert other["database_ids"]["clinvar"] == []
    second_sample = variants.sample_variants(record["id"], 2, limit=100)
    assert [item["alternate"] for item in second_sample["items"]] == ["T"]
    assert second_sample["items"][0]["clinvar_evidence"]["availability"] == "NOT_FOUND"
    calls.clear()
    monkeypatch.setenv("HELPER_CLINVAR_OFFLINE", "1")
    offline = variants.sample_variant_detail(record["id"], 1, ids["G"], refresh_clinvar=True)
    assert offline["clinvar_evidence"] == detail["clinvar_evidence"]
    assert calls == []


def test_variant_liftover_projects_the_exact_indexed_allele(monkeypatch):
    detail = {
        "reference_build": "GRCh37", "chromosome": "1", "position": 12033120,
        "reference": "G", "alternate": "C",
    }
    expected = {"status": "mapped", "target": {"reference_build": "GRCh38"}}
    monkeypatch.setattr(variants, "_entry", lambda identifier: {"database": Path("index")})
    monkeypatch.setattr(variants, "_entry_database", lambda entry: entry["database"])
    monkeypatch.setattr(variants.variant_query, "variant_identity", lambda *args: detail)
    monkeypatch.setattr(liftover, "project_variant", lambda *args: expected)

    result = variants.sample_variant_liftover("RUN", 1, 99)

    assert result == expected


def test_variant_gnomad_frequency_uses_the_exact_indexed_allele(monkeypatch):
    detail = {
        "reference_build": "GRCh38", "chromosome": "1", "position": 11973063,
        "reference": "G", "alternate": "C",
    }
    expected = {"status": "observed", "dataset": "gnomad_r4", "af": 0.00002}
    captured = []
    monkeypatch.setattr(variants, "_entry", lambda identifier: {"database": Path("index")})
    monkeypatch.setattr(variants, "_entry_database", lambda entry: entry["database"])
    monkeypatch.setattr(variants.variant_query, "variant_identity", lambda *args: detail)
    monkeypatch.setattr(
        gnomad_frequency, "lookup_variant",
        lambda *args, **kwargs: captured.append(args) or expected,
    )

    result = variants.sample_variant_gnomad_frequency("RUN", 1, 99)

    assert result == expected
    assert captured == [("GRCh38", "1", 11973063, "G", "C")]


def test_panelapp_knowledge_routes_delegate_to_client(monkeypatch):
    monkeypatch.setattr(variants.panelapp, "search_panels", lambda query, limit: {
        "query": query, "panels": [{"id": 7}], "limit": limit,
    })
    monkeypatch.setattr(variants.panelapp, "panel_detail", lambda panel_id, version: {
        "id": panel_id, "version": version, "genes": {"green": ["GENE1"]},
    })

    assert variants.panelapp_panels("ataxia", 5)["panels"] == [{"id": 7}]
    assert variants.panelapp_panel(7, "2.1")["genes"]["green"] == ["GENE1"]


def test_combined_gene_panel_catalog_includes_acmg_versions_when_panelapp_is_offline(monkeypatch):
    monkeypatch.setattr(
        variants.panelapp, "list_panels",
        lambda: (_ for _ in ()).throw(variants.panelapp.PanelAppError("offline")),
    )

    result = variants.gene_panel_catalog()

    assert result["panelapp_count"] == 0
    assert result["sf_count"] == 4
    assert result["panels"][0]["name"] == "ACMG Secondary Findings v3.3"
    assert result["warning"] == "offline"


def test_api_reports_missing_artifacts_without_starting_a_task(tmp_path):
    run_dir = tmp_path / "empty-run"
    run_dir.mkdir()
    record = history.create({"run_id": "EMPTY", "run_dir": str(run_dir), "samples": []})
    background = CapturingBackgroundTasks()

    with pytest.raises(HTTPException) as error:
        variants.start_variant_index(record["id"], background)
    assert error.value.status_code == 409
    assert background.task is None


def test_history_identifier_keeps_run_databases_isolated(tmp_path):
    first = archived_run(tmp_path, "RUN-A", 10)
    second = archived_run(tmp_path, "RUN-B", 99)
    for record in (first, second):
        background = CapturingBackgroundTasks()
        variants.start_variant_index(record["id"], background)
        background.task(*background.args)

    first_sample = variants.variant_samples(first["id"])["samples"][0]["sample_id"]
    second_sample = variants.variant_samples(second["id"])["samples"][0]["sample_id"]
    first_page = variants.sample_variants(first["id"], first_sample, limit=100)
    second_page = variants.sample_variants(second["id"], second_sample, limit=100)

    assert first_page["items"][0]["position"] == 10
    assert second_page["items"][0]["position"] == 99


def test_variant_carriers_include_other_indexed_runs(tmp_path):
    first = archived_run(tmp_path, "RUN-CARRIER-A", 42)
    second = archived_run(tmp_path, "RUN-CARRIER-B", 42)
    for record in (first, second):
        background = CapturingBackgroundTasks()
        variants.start_variant_index(record["id"], background)
        background.task(*background.args)

    sample_id = variants.variant_samples(first["id"])["samples"][0]["sample_id"]
    variant_id = variants.sample_variants(first["id"], sample_id, limit=10)["items"][0]["variant_id"]
    focused = variants.sample_variants(
        first["id"], sample_id, limit=1, variant_id=variant_id
    )
    carriers = variants.sample_variant_carriers(first["id"], sample_id, variant_id)

    assert [item["variant_id"] for item in focused["items"]] == [variant_id]
    assert carriers["same_run"][0]["display_name"] == "S1"
    assert carriers["same_run"][0]["variant_id"] == variant_id
    assert [(item["run_id"], item["display_name"]) for item in carriers["historical"]] == [
        ("RUN-CARRIER-B", "S1")
    ]
    assert carriers["historical"][0]["variant_id"]


def test_batched_carrier_counts_group_samples_and_deduplicate_restarted_runs(tmp_path):
    current = archived_run(tmp_path, "RUN-CURRENT", 42)
    previous = archived_run(tmp_path, "RUN-PREVIOUS", 42)
    different = archived_run(tmp_path, "RUN-DIFFERENT-ALLELE", 42)
    history.create(dict(current, status="failed"))
    history.create(dict(previous, status="failed"))
    for record in (current, previous, different):
        variant_indexer.index_run(record)

    sample_id = variants.variant_samples(current["id"])["samples"][0]["sample_id"]
    database = variant_indexer.index_path(current["run_dir"])
    with store.connect(database) as db:
        run_id = db.execute("SELECT id FROM runs").fetchone()[0]
        first_analysis = db.execute("SELECT id FROM analyses WHERE sample_id=?", (sample_id,)).fetchone()[0]
        store.record_call(db, first_analysis, 1, "Second caller", "0/1")
        for name, genotype in (("hom", "1|1"), ("hemi", "1"), ("ref", "0/0")):
            sample = store.register_sample(db, name, name)
            analysis = store.register_analysis(db, name, run_id, sample, "sample")
            store.record_call(db, analysis, 1, "GATK", genotype)
        private_id = store.get_or_create_variant(db, "GRCh38", "1", 43, "A", "G", "SNV")
        store.record_call(db, first_analysis, private_id, "GATK", "0/1")
    with store.connect(variant_indexer.index_path(previous["run_dir"])) as db:
        db.execute("UPDATE calls SET genotype='1/1'")
    with store.connect(variant_indexer.index_path(different["run_dir"])) as db:
        db.execute("UPDATE variants SET alternate='T'")

    request = variants.CarrierCountsRequest(variant_ids=[1, private_id, 999])
    response = variants.sample_carrier_counts(current["id"], sample_id, request)
    assert response == {"counts": {
        1: {
            "same_run": {"total": 3, "heterozygous": 1, "homozygous": 1, "other": 1},
            "historical": {"total": 1, "heterozygous": 0, "homozygous": 1, "other": 0},
        },
        private_id: {
            "same_run": {"total": 1, "heterozygous": 1, "homozygous": 0, "other": 0},
            "historical": {"total": 0, "heterozygous": 0, "homozygous": 0, "other": 0},
        },
    }, "skipped": 0}
    detail = variants.sample_variant_carriers(current["id"], sample_id, 1)
    assert {carrier["display_name"] for carrier in detail["same_run"]} == {"S1", "hom", "hemi"}
    assert len(detail["historical"]) == 1


def test_history_attempts_sharing_a_run_directory_are_deduplicated(tmp_path):
    original = archived_run(tmp_path, "RUN-SHARED", 10)
    retry = history.create(dict(original, id="ignored", status="failed"))

    first_background = CapturingBackgroundTasks()
    variants.start_variant_index(original["id"], first_background)
    first_background.task(*first_background.args)

    retry_background = CapturingBackgroundTasks()
    variants.start_variant_index(retry["id"], retry_background)
    retry_background.task(*retry_background.args)

    listed = variants.indexed_variant_runs()["runs"]
    assert len(listed) == 1
    assert listed[0]["history_id"] == retry["id"]
    samples = variants.variant_samples(retry["id"])["samples"]
    assert len(samples) == 1
    assert samples[0]["call_count"] == 1


def test_concurrent_attempts_for_same_directory_share_one_lock(tmp_path):
    original = archived_run(tmp_path, "RUN-LOCKED", 10)
    retry = history.create(dict(original, id="ignored", status="failed"))
    background = CapturingBackgroundTasks()
    variants.start_variant_index(original["id"], background)

    with pytest.raises(HTTPException) as error:
        variants.start_variant_index(retry["id"], CapturingBackgroundTasks())
    assert error.value.status_code == 409
    assert "already running" in error.value.detail

    background.task(*background.args)
