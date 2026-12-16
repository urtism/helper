import {vusScoreTier} from "./acmg-vus.js";
import {installVariantTooltips} from "./variant-tooltips.js?v=20261215-annotation-display";

const ROW_HEIGHT = 36;
const PAGE_SIZE = 200;
const OVERSCAN = 8;
const STYLESHEET_URL = new URL("./variant-browser.css?v=20261215-annotation-indicators", import.meta.url).href;
const IGV_THEME_URL = new URL("./igv-theme.css?v=20261008-2", import.meta.url).href;
const IGV_MODULE_URL = "https://cdn.jsdelivr.net/npm/igv@3.8.5/dist/igv.esm.min.js";
const CLINICAL_BROWSER_URL = new URL("./clinical-browser.html?v=20261009-1", import.meta.url);
const COLUMN_STORAGE_KEY = "helper-variant-column-order-v7";
const COLUMN_WIDTH_STORAGE_KEY = "helper-variant-column-widths-v5";
const ACMG_CLASSES = {PATHOGENIC: ["P", "pathogenic"], LIKELY_PATHOGENIC: ["LP", "likely-pathogenic"],
  VUS: ["VUS", "other"], LIKELY_BENIGN: ["LB", "likely-benign"], BENIGN: ["B", "benign"],
  NOT_EVALUATED: ["Non valutata", "other"]};
const VARIANT_COLUMNS = [
  {key: "filter_alert", label: "", width: 34},
  {key: "priority", label: "Priority", width: 88},
  {key: "genotypes", label: "GT", width: 85},
  {key: "gene", label: "Gene", width: 110},
  {key: "hgvsc", label: "HGVSc", width: 160},
  {key: "hgvsp", label: "HGVSp", width: 160},
  {key: "population_af", label: "AF_max", width: 85},
  {key: "acmg_classification", label: "ACMG", width: 144},
  {key: "clinvar_local", label: "ClinVar", width: 220},
  {key: "consequence", label: "Consequence", width: 180},
  {key: "exon_intron", label: "Exon / intron", width: 105},
  {key: "depth", label: "DP", width: 65},
  {key: "allele_fraction", label: "VAF", width: 75},
  {key: "carrier_counts", label: "Carriers", width: 100},
  {key: "transcript", label: "Transcript", width: 150},
];
const VARIANT_COLUMNS_BY_KEY = new Map(VARIANT_COLUMNS.map(column => [column.key, column]));
const SORTABLE_VARIANT_COLUMNS = new Map([
  ["priority", {firstDirection: "desc", description: "by review priority; highest score first"}],
  ["gene", {firstDirection: "asc", description: "alphabetically"}],
  ["population_af", {firstDirection: "asc", description: "by AF_max; missing AF is the lowest value"}],
  ["consequence", {firstDirection: "asc", description: "alphabetically"}],
]);
const FORMAT_FIELD_LABELS = {
  PS: "Phase set (PS)", PID: "Phase ID (PID)", PGT: "Phased genotype (PGT)",
  FT: "Sample filter (FT)", MIN_DP: "Minimum depth (MIN_DP)",
  RGQ: "Reference genotype quality (RGQ)", PL: "Genotype likelihoods (PL)",
  GL: "Log genotype likelihoods (GL)", GP: "Genotype probabilities (GP)",
  SB: "Strand-bias counts (SB)", SAC: "Strand allele counts (SAC)",
  F1R2: "F1R2 allele counts", F2R1: "F2R1 allele counts",
  ADF: "Forward allele depths (ADF)", ADR: "Reverse allele depths (ADR)",
  RO: "Reference observations (RO)", AO: "Alternate observations (AO)",
  QR: "Reference quality sum (QR)", QA: "Alternate quality sum (QA)",
  MQ: "Mapping quality (MQ)", TLOD: "Tumor log odds (TLOD)",
  NLOD: "Normal log odds (NLOD)", FDP: "Filtered depth (FDP)",
  FS: "Fisher strand bias (FORMAT/FS)", SOR: "Strand odds ratio (FORMAT/SOR)",
};
const FORMAT_FIELD_ORDER = [
  "PS", "PID", "PGT", "MIN_DP", "FDP", "RO", "AO", "RGQ", "PL", "GL", "GP",
  "MQ", "FS", "SOR", "SB", "SAC", "F1R2", "F2R1", "QR", "QA", "TLOD", "NLOD", "FT",
];
const SITE_QUALITY_FIELDS = [
  ["QD", "Quality by depth (QD)", "QC_LOW_QD"],
  ["FS", "Fisher strand bias (FS)", "QC_HIGH_FS"],
  ["SOR", "Strand odds ratio (SOR)", "QC_HIGH_SOR"],
  ["MQ", "RMS mapping quality (MQ)", "QC_LOW_MQ"],
  ["MQRankSum", "Mapping quality rank sum", "QC_LOW_MQ_RANK_SUM"],
  ["ReadPosRankSum", "Read position rank sum", "QC_READ_END_BIAS"],
  ["BaseQRankSum", "Base quality rank sum", "QC_LOW_BASEQ_RANK_SUM"],
  ["DP", "Site depth (INFO/DP)"], ["AC", "Alternate allele count (AC)"], ["AN", "Called allele count (AN)"],
  ["ExcessHet", "Excess heterozygosity"], ["TLOD", "Tumor log odds (TLOD)"], ["NLOD", "Normal log odds (NLOD)"],
];
const QUALITY_FILTER_LABELS = {
  QC_LOW_DP: "Sample read depth (DP) is below 20.",
  QC_LOW_ALT_DEPTH: "The called alternate allele has fewer than 5 supporting reads.",
  QC_LOW_GQ: "Genotype confidence (GQ) is below 20.",
  QC_LOW_AF: "The alternate read fraction is below 25% in a biallelic autosomal heterozygote.",
  QC_LOW_QD: "Site quality relative to depth (QD) is below 2.",
  QC_HIGH_FS: "Fisher strand bias (FS) exceeds 60 for SNVs or 200 for indels.",
  QC_HIGH_SOR: "Strand odds ratio (SOR) exceeds 3 for this SNV.",
  QC_LOW_MQ: "Root-mean-square mapping quality (MQ) is below 40 for this SNV.",
  QC_LOW_MQ_RANK_SUM: "ALT-supporting reads map less confidently than REF reads. MQRankSum is below −12.5 for this SNV.",
  QC_READ_END_BIAS: "ALT tends to occur near read ends. ReadPosRankSum is below −8 for SNVs or −20 for indels.",
  QC_LOW_BASEQ_RANK_SUM: "ALT-supporting bases have lower quality than REF bases. BaseQRankSum is below the configured cutoff.",
  QC_ALLELE_BALANCE_OUTLIER: "The alternate read fraction is above 75% in a biallelic autosomal heterozygote.",
  LOW_DEPTH: "Read depth is below the configured threshold.",
  LOW_VAF: "The alternate read fraction is below the configured threshold.",
  LOW_ALTERNATE_DEPTH: "Too few reads support the alternate allele.",
  LOW_QUAL: "Variant calling confidence (QUAL) is below the configured threshold.",
  LOW_MAPQ: "Mapping quality is below the configured threshold.",
  LOW_BASEQUAL: "The quality of bases supporting the variant is below the configured threshold.",
  LOW_GQ: "Genotype confidence is below the configured threshold.",
  LOW_QD: "Site quality relative to depth is below the configured threshold.",
  LOW_CALLER_SUPPORT: "Fewer callers passed than required for the consensus call.",
  GT_CONFLICT: "Passing callers reported conflicting genotypes.",
  CALLER_FILTER_DISCORDANCE: "Some callers passed the variant and others flagged it.",
  STRAND_BIAS: "Alternate observations are imbalanced between sequencing strands.",
  HIGH_FS: "Fisher strand bias exceeds the configured threshold.",
  HIGH_SOR: "Strand odds ratio exceeds the configured threshold.",
  READ_POSITION_BIAS: "ALT-supporting reads show a bias in the position of the variant within the read.",
  MISSING_DP: "Read depth is unavailable.",
  MISSING_ALT_DEPTH: "Alternate read depth is unavailable.",
  MISSING_AF: "The alternate read fraction is unavailable.",
  MISSING_GQ: "Genotype confidence is unavailable.",
};
const QUALITY_FILTER_ALIASES = {
  LOW_DP: "LOW_DEPTH", LOW_AF: "LOW_VAF", LOW_FREQ: "LOW_VAF",
  LOW_AD: "LOW_ALTERNATE_DEPTH", LOW_ALT_DEPTH: "LOW_ALTERNATE_DEPTH",
  LOWQUAL: "LOW_QUAL", LOW_MAPQUAL: "LOW_MAPQ",
  LOW_CALLER_SUPP: "LOW_CALLER_SUPPORT", ALT_STRAND_BIAS: "STRAND_BIAS",
};
const POPULATION_LABELS = {
  AF: "Overall", AFR: "African", AMR: "Admixed American", AMI: "Amish",
  ASJ: "Ashkenazi Jewish", EAS: "East Asian", FIN: "Finnish", MID: "Middle Eastern",
  NFE: "Non-Finnish European", EUR: "European", SAS: "South Asian", OTH: "Other",
  REMAINING: "Remaining individuals", AA: "African American", EA: "European American",
};

function node(tag, text, className) {
  const element = document.createElement(tag);
  if (text !== undefined) element.textContent = text;
  if (className) element.className = className;
  return element;
}

function value(value, fallback = "—") {
  return value === null || value === undefined || value === "" ? fallback : String(value);
}

function acmgBadges(records, showCounts = false) {
  const badges = [];
  for (const [classification, [label, style]] of Object.entries(ACMG_CLASSES)) {
    const scores = records.filter(record => record.classification === classification)
      .map(record => vusScoreTier(classification, record.points));
    for (const tier of classification === "VUS" ? ["high", "mid", "low", null] : [null]) {
      const count = scores.filter(score => score === tier).length;
      if (!count) continue;
      const text = showCounts && tier ? `${label} ${tier}` : label;
      const badge = node("span", `${text}${showCounts && count > 1 ? ` (${count})` : ""}`, `clinvar-classification ${style}`);
      badge.dataset.classification = classification;
      if (tier) badge.dataset.vusTier = tier;
      badges.push(badge);
    }
  }
  return badges;
}

function firstEvidence(...values) {
  return values.find(item => item !== undefined && item !== null && item !== "" && item !== ".");
}

function formatVaf(raw) {
  const fraction = Number(firstEvidence(raw));
  return Number.isFinite(fraction)
    ? fraction.toLocaleString(undefined, {style: "percent", maximumFractionDigits: 2})
    : undefined;
}

function filterCodes(status) {
  return [...new Set(String(status ?? "").split(/[;,]/).map(code => code.trim())
    .filter(code => code && code !== "." && code.toUpperCase() !== "PASS"))];
}

function filterTooltip(trigger, label, groups, message) {
  const wrapper = node("span", undefined, "detail-filter-control");
  trigger.tabIndex = 0;
  const tooltip = node("span");
  tooltip.setAttribute("role", "tooltip");
  tooltip.append(node("strong", label));
  for (const [heading, codes] of groups) {
    if (!codes.length) continue;
    if (heading) tooltip.append(node("strong", heading));
    const list = node("ul");
    for (const code of codes) {
      const key = code.toUpperCase().replaceAll("-", "_");
      const explanation = QUALITY_FILTER_LABELS[QUALITY_FILTER_ALIASES[key] || key]
        || "Filter reported by the caller. No description is available.";
      list.append(node("li", `${code} · ${explanation}`));
    }
    tooltip.append(list);
  }
  if (message) tooltip.append(node("span", message));
  wrapper.append(trigger, tooltip);
  return wrapper;
}

function selectedAnnotationGenes(workspace) {
  const genes = workspace.gene ? [workspace.gene] : workspace.filters?.genes || [];
  return new Set(genes.map(gene => gene.toUpperCase()));
}

function displayedAnnotation(item, genes) {
  // The backend orders representatives by impact, overlap and gene name.
  return item.display_annotations?.find(row => !genes.size || genes.has(row.gene.toUpperCase()));
}

function annotationDescription(annotation) {
  return [annotation.transcript, annotation.transcript_type, annotation.consequence, annotation.impact].filter(Boolean).join(" · ");
}

function annotationHint(symbol, label, descriptions) {
  const wrapper = node("span", undefined, "annotation-hint");
  const button = node("button", symbol, "annotation-hint-button");
  button.type = "button";
  button.dataset.tooltipOnClick = "";
  button.setAttribute("aria-label", label);
  button.addEventListener("click", event => event.stopPropagation());
  button.addEventListener("keydown", event => event.stopPropagation());
  const tooltip = node("span");
  tooltip.setAttribute("role", "tooltip");
  const list = node("ul");
  list.append(...descriptions.map(text => node("li", text)));
  tooltip.append(node("strong", label), list);
  wrapper.append(button, tooltip);
  return wrapper;
}

class VariantBrowser extends HTMLElement {
  constructor() {
    super();
    this.attachShadow({mode: "open"});
    this.apiBase = "/api/variants";
    this.routePrefix = "variants";
    this.runs = [];
    this.runPolls = new Map();
    this.selectedRun = null;
    this.samples = [];
    this.workspaces = new Map();
    this.activeWorkspace = null;
    this.routeHandler = () => this.restoreRoute();
    this.activated = false;
    this.visibilityObserver = null;
    this.viewportObserver = null;
    this.allowArchivedImport = false;
    this.columnOrder = this.loadColumnOrder();
    this.columnWidths = this.loadColumnWidths();
    this.draggedColumn = null;
    this.draggedWorkspace = null;
    this.detailPanelWidth = 46;
    this.activePickerId = null;
    this.igvLibrary = null;
    this.messageHandler = event => this.handleArchivedRunFiles(event);
  }

  connectedCallback() {
    this.apiBase = (this.getAttribute("api-base") || "/api/variants").replace(/\/$/, "");
    this.routePrefix = this.getAttribute("route-prefix") || "variants";
    this.allowArchivedImport = this.hasAttribute("allow-archived-import");
    const archiveAction = this.allowArchivedImport
      ? '<button id="add-archived-run" type="button">Add archived run</button>' : "";
    this.shadowRoot.innerHTML = `
      <link rel="stylesheet" href="${STYLESHEET_URL}">
      <div class="variant-app">
        <details id="run-drawer" class="run-drawer" open>
          <summary><span>VCF sources · Open from run / External upload</span><strong id="active-run-label">Select a source</strong></summary>
          <div class="run-drawer-body">
            <div class="run-browser-controls">
              ${archiveAction}
              <button id="upload-external-vcf" type="button">Upload external VCF</button>
              <input id="external-vcf-file" type="file" accept=".vcf,.vcf.gz" hidden>
              <input id="run-search" type="search" placeholder="Search run, panel, pipeline…" aria-label="Search variant runs">
            </div>
            <div id="run-list" class="run-list"></div>
          </div>
        </details>
        <p id="status" class="status" aria-live="polite">Loading runs…</p>
        <div id="variant-layout" class="layout">
          <aside id="sample-panel" class="sample-panel">
            <button id="sample-panel-toggle" class="sample-panel-toggle" type="button" aria-expanded="true" title="Hide samples">
              <span class="sample-toggle-label">Samples</span><span class="sample-toggle-icon" aria-hidden="true">‹</span>
            </button>
            <div class="sample-panel-body">
              <div id="sample-toolbar" class="sample-toolbar" hidden>
                <div><span id="sample-count"></span></div>
                <input id="sample-search" type="search" placeholder="Search sample…" aria-label="Search samples in selected run">
              </div>
              <div id="sample-strip" class="sample-strip"></div>
            </div>
          </aside>
          <main class="content">
            <div id="workspace-tabs" class="workspace-tabs"></div>
            <div id="workspace" class="workspace-empty">Select an indexed run and open a sample.</div>
          </main>
        </div>
        <div id="dialog-layer"></div>
      </div>`;
    this.disposeTooltips?.();
    this.disposeTooltips = installVariantTooltips(this.shadowRoot);
    this.shadowRoot.querySelector("#run-search").addEventListener("input", () => this.renderRuns());
    const externalFile = this.shadowRoot.querySelector("#external-vcf-file");
    this.shadowRoot.querySelector("#upload-external-vcf").addEventListener("click", () => externalFile.click());
    externalFile.addEventListener("change", async () => {
      const file = externalFile.files[0];
      if (!file) return;
      const assembly = window.prompt("Confirm genome assembly explicitly: GRCh37 or GRCh38 (required even if metadata are absent).", "");
      if (!assembly) return;
      this.setStatus("Validating and indexing external VCF locally…");
      try {
        const response = await fetch(`${this.apiBase}/external-sources?assembly=${encodeURIComponent(assembly)}`, {method: "POST", body: file, headers: {"Content-Type": "application/octet-stream", "X-VCF-Filename": encodeURIComponent(file.name)}});
        const result = await response.json();
        if (!response.ok) throw new Error(result.detail || "VCF upload failed");
        await this.refreshRuns();
        await this.selectRun(result.source_id);
      } catch (error) { this.setStatus(error.message, true); }
      externalFile.value = "";
    });
    this.shadowRoot.querySelector("#sample-search").addEventListener("input", () => this.renderSamples());
    this.shadowRoot.querySelector("#sample-panel-toggle").addEventListener("click", () => this.toggleSamplePanel());
    this.shadowRoot.querySelector("#add-archived-run")?.addEventListener("click", () => this.openArchivedRunPicker());
    window.addEventListener("hashchange", this.routeHandler);
    if (this.allowArchivedImport) window.addEventListener("message", this.messageHandler);
    if ("IntersectionObserver" in window) {
      this.visibilityObserver = new IntersectionObserver(entries => {
        if (entries.some(entry => entry.isIntersecting)) this.activate();
      });
      this.visibilityObserver.observe(this);
    } else {
      this.activate();
    }
  }

  disconnectedCallback() {
    this.disposeTooltips?.();
    for (const poll of this.runPolls.values()) poll.controller.abort();
    this.runPolls.clear();
    window.removeEventListener("hashchange", this.routeHandler);
    if (this.allowArchivedImport) window.removeEventListener("message", this.messageHandler);
    this.visibilityObserver?.disconnect();
    this.viewportObserver?.disconnect();
    for (const workspace of this.workspaces.values()) {
      workspace.pageController?.abort();
      workspace.focusVariantController?.abort();
      workspace.detailController?.abort();
      workspace.liftoverController?.abort();
      workspace.gnomadFrequencyController?.abort();
      workspace.carrierController?.abort();
      workspace.carrierCountsController?.abort();
      workspace.genePhenotypeController?.abort();
      workspace.classificationController?.abort();
      window.clearTimeout(workspace.genePhenotypeTimer);
      this.removeIgvBrowser(workspace);
      if (workspace.clinicalFrame) workspace.clinicalFrame.src = "about:blank";
    }
  }

  activate() {
    if (this.activated) return;
    this.activated = true;
    this.visibilityObserver?.disconnect();
    this.refreshRuns(true);
  }

  async request(path, options = {}) {
    const {responseCache, ...fetchOptions} = options;
    if (responseCache?.etag && responseCache.payload) {
      const headers = new Headers(fetchOptions.headers);
      headers.set("If-None-Match", responseCache.etag);
      fetchOptions.headers = headers;
    }
    const response = await fetch(`${this.apiBase}${path}`, fetchOptions);
    if (response.status === 304 && responseCache?.payload) return responseCache.payload;
    let payload;
    try { payload = await response.json(); } catch { payload = {}; }
    if (!response.ok) {
      if (responseCache) { delete responseCache.etag; delete responseCache.payload; }
      throw new Error(payload.detail || `${response.status} ${response.statusText}`);
    }
    if (responseCache) {
      responseCache.etag = response.headers.get("ETag");
      responseCache.payload = payload;
    }
    return payload;
  }

  expandVariantTable(payload) {
    if (!["helper-variant-table-compact-v1", "helper-variant-table-compact-v2"].includes(payload.format)) return payload;
    const shared = payload.shared;
    const expand = index => {
      if (!Array.isArray(shared) || !Number.isInteger(index) || index < 0 || index >= shared.length) {
        throw new Error("Invalid compact variant table; reload the application.");
      }
      return structuredClone(shared[index]);
    };
    return {...payload.table, items: (payload.table.items || []).map(item => {
      const row = {...item};
      if (payload.format === "helper-variant-table-compact-v2" && "priority" in item) row.priority = expand(item.priority);
      if (item.filter_data && "annotations" in item.filter_data) row.filter_data = {...item.filter_data,
        annotations: (item.filter_data.annotations || []).map(expand)};
      if (item.clinvar_evidence && "provenance" in item.clinvar_evidence) {
        row.clinvar_evidence = {...item.clinvar_evidence, provenance: expand(item.clinvar_evidence.provenance)};
      }
      return row;
    })};
  }

  expandVariantDetail(payload) {
    if (payload.format !== "helper-variant-detail-compact-v1") return payload;
    const shared = payload.shared;
    const expand = index => {
      if (!Array.isArray(shared) || !Number.isInteger(index) || index < 0 || index >= shared.length) {
        throw new Error("Invalid compact variant detail; reload the application.");
      }
      return shared[index];
    };
    const detail = {...payload.detail};
    detail.annotations = (detail.annotations || []).map(annotation => {
      const row = {...annotation};
      if ("release_resources" in row) row.release_resources = expand(row.release_resources);
      return row;
    });
    if (detail.interpretation_context) {
      detail.interpretation_context = {...detail.interpretation_context, annotations:
        (detail.interpretation_context.annotations || []).map(annotation => ({...annotation,
          contexts: (annotation.contexts || []).map(choice => {
            const row = {...choice};
            for (const key of ["context", "origin"]) if (key in row) row[key] = expand(row[key]);
            return row;
          }),
        })),
      };
    }
    return detail;
  }

  setStatus(message, error = false) {
    const status = this.shadowRoot.querySelector("#status");
    status.textContent = message || "";
    status.classList.toggle("error", error);
  }

  openSourceRegistryPanel() {
    const layer = this.shadowRoot.querySelector("#dialog-layer");
    const opener = document.activeElement;
    const backdrop = node("div", undefined, "dialog-backdrop");
    const dialog = node("section", undefined, "source-registry-dialog");
    dialog.setAttribute("role", "dialog");
    dialog.setAttribute("aria-modal", "true");
    dialog.setAttribute("aria-labelledby", "source-registry-dialog-title");
    const heading = node("div", undefined, "dialog-heading");
    const headingText = node("div");
    const title = node("h4", "Evidence source registry");
    title.id = "source-registry-dialog-title";
    headingText.append(
      title,
      node("p", "Releases and local snapshots currently used for variant interpretation. Source dates and local snapshot dates are kept separate."),
    );
    const close = node("button", "×", "dialog-close");
    close.setAttribute("aria-label", "Close evidence source registry");
    heading.append(headingText, close);
    const summary = node("p", "Loading source registry…", "source-registry-dialog-summary");
    const body = node("div", undefined, "source-registry-body");
    const list = node("div", undefined, "source-registry-list");
    list.setAttribute("aria-live", "polite");
    body.append(list);
    dialog.append(heading, summary, body);
    backdrop.append(dialog);
    const closeDialog = () => {
      document.removeEventListener("keydown", onKeydown);
      layer.replaceChildren();
      opener?.focus?.();
    };
    const onKeydown = event => {
      if (event.key === "Escape") closeDialog();
    };
    close.addEventListener("click", closeDialog);
    backdrop.addEventListener("click", event => {
      if (event.target === backdrop) closeDialog();
    });
    document.addEventListener("keydown", onKeydown);
    layer.replaceChildren(backdrop);
    close.focus();
    this.loadSourceRegistry(summary, list);
  }

  async loadSourceRegistry(summary, list) {
    try {
      const payload = await this.request("/knowledge/sources");
      const sources = payload.sources || [];
      const counts = payload.summary || {};
      const stateParts = [
        [counts.synchronized, "synchronized"], [counts.on_demand, "on demand"],
        [counts.bundled, "bundled"], [counts.stale, "stale"],
        [counts.unavailable, "unavailable"],
      ].filter(([count]) => Number(count) > 0).map(([count, label]) => `${count} ${label}`);
      summary.textContent = stateParts.join(" · ") || `${sources.length} sources`;
      const header = node("div", undefined, "source-registry-row source-registry-header");
      ["Source", "Use", "Release / version", "Source updated", "Local snapshot", "State"].forEach(label => {
        header.append(node("span", label));
      });
      const rows = sources.map(source => this.sourceRegistryRow(source));
      list.replaceChildren(...(rows.length ? [header, ...rows] : [node("p", "No evidence sources are registered.", "empty")]));
    } catch (error) {
      summary.textContent = "Unavailable";
      list.replaceChildren(node("p", error.message || "The source registry could not be loaded.", "inline-error"));
    }
  }

  sourceRegistryRow(source) {
    const row = node("div", undefined, "source-registry-row");
    const sourceCell = node("div", undefined, "source-registry-source");
    const sourceLink = node("a", source.name || source.id);
    sourceLink.href = source.source_url || "#";
    sourceLink.target = "_blank";
    sourceLink.rel = "noopener noreferrer";
    sourceCell.append(sourceLink);
    if (source.record_count) {
      sourceCell.append(node("small", `${Number(source.record_count).toLocaleString()} records`));
    }
    const release = node("div", undefined, "source-registry-release");
    release.append(node("strong", value(source.release)));
    if (source.note) release.append(node("small", source.note));
    const statusLabel = this.sourceRegistryStatusLabel(source.status);
    const statusDescription = this.sourceRegistryStatusDescription(source.status);
    const status = node("span", statusLabel, `source-registry-status ${source.status || "unavailable"}`);
    status.title = statusDescription;
    status.tabIndex = 0;
    status.setAttribute("aria-label", `${statusLabel}: ${statusDescription}`);
    row.append(
      sourceCell,
      node("span", value(source.role)),
      release,
      node("time", this.sourceRegistryDate(source.data_updated_at, "Not captured")),
      node("time", this.sourceRegistryDate(source.synchronized_at, source.status === "bundled" ? "Bundled" : "Not cached")),
      status,
    );
    return row;
  }

  sourceRegistryDate(raw, fallback) {
    if (!raw) return fallback;
    if (/^\d{4}$/.test(String(raw))) return String(raw);
    const parsed = new Date(raw);
    if (Number.isNaN(parsed.getTime())) return String(raw);
    const hasTime = String(raw).includes("T") || String(raw).includes(":");
    return new Intl.DateTimeFormat(undefined, hasTime
      ? {dateStyle: "medium", timeStyle: "short"} : {dateStyle: "medium"}).format(parsed);
  }

  sourceRegistryStatusLabel(status) {
    return ({
      synchronized: "Synchronized", on_demand: "On demand", bundled: "Bundled",
      stale: "Update due", unavailable: "Unavailable",
    })[status] || value(status, "Unavailable");
  }

  sourceRegistryStatusDescription(status) {
    return ({
      synchronized: "A local snapshot is available and is still within its expected refresh interval. It is not a real-time connection to the source.",
      on_demand: "Data are retrieved only when the related variant or gene is requested, then retained in a temporary local cache.",
      bundled: "This versioned dataset is included with the application and does not require a remote synchronization.",
      stale: "A local snapshot is available, but it has exceeded its expected refresh interval and should be updated.",
      unavailable: "No valid local snapshot is currently available, so evidence from this source may be missing.",
    })[status] || "Source status is not defined.";
  }

  async refreshRuns(restore = false) {
    this.setStatus("Loading variant runs…");
    try {
      const payload = await this.request("/runs");
      this.runs = payload.runs || [];
      this.renderRuns();
      for (const run of this.runs) {
        if (run.index_status === "indexing") this.pollIndex(run.history_id, false);
      }
      this.setStatus(`${this.runs.length} run${this.runs.length === 1 ? "" : "s"} available`);
      if (restore) await this.restoreRoute();
    } catch (error) {
      this.setStatus(error.message, true);
      this.shadowRoot.querySelector("#run-list").replaceChildren(
        node("p", "Variant runs could not be loaded.", "empty")
      );
    }
  }

  runPreparationCells(run) {
    const preparation = run.priority_preparation;
    const status = preparation?.status;
    const active = ["queued", "running", "interrupted"].includes(status);
    const ready = status === "complete" || status === "partial";
    const phase = ready && preparation.acmg_preparation ? "ACMG" : preparation?.phase;
    const label = active ? (phase === "ACMG" ? "Preparing ACMG" : phase === "TABLES" ? "Preparing sample tables" : "Preparing evidence")
      : ({complete: "Complete", partial: "Ready · evidence incomplete", stale: "Evidence outdated",
          not_started: "Evidence not prepared", failed: "Preparation failed"})[status] || run.index_status;
    const tone = active ? "indexing" : status === "partial" || status === "stale" ? "pending" : status || run.index_status;
    const stageCell = node("div", undefined, "run-stage");
    stageCell.id = `run-stage-${run.history_id}`;
    stageCell.append(node("span", label, `badge ${tone}`));
    const progressCell = node("div", undefined, "run-progress");
    progressCell.id = `run-progress-${run.history_id}`;
    if (active || ready) {
      const progress = phase === "ACMG" ? preparation.acmg_preparation
        : phase === "TABLES" ? preparation.table_preparation : preparation;
      const unit = phase === "ACMG" ? "Sample–variant pairs" : phase === "TABLES" ? "Samples" : "Variants";
      const bar = node("progress", undefined, `run-progress-bar ${tone}`);
      bar.setAttribute("aria-label", `${label} for ${run.run_id || "run"} in ${unit.toLowerCase()}`);
      if (progress?.total > 0) {
        bar.max = progress.total;
        bar.value = progress.attempted ?? 0;
      } else if (ready) {
        bar.max = 1;
        bar.value = 1;
      }
      if (Number.isFinite(progress?.total)) {
        const count = `${(progress.attempted ?? 0).toLocaleString()} / ${progress.total.toLocaleString()}`;
        const caption = node("div", undefined, "run-progress-caption");
        caption.append(node("span", unit), node("span", count, "run-progress-count"));
        progressCell.append(caption);
      }
      progressCell.append(bar);
    }
    return [stageCell, progressCell];
  }

  renderRuns() {
    const query = this.shadowRoot.querySelector("#run-search").value.trim().toLowerCase();
    const filtered = this.runs.filter(run => JSON.stringify(run).toLowerCase().includes(query));
    const list = this.shadowRoot.querySelector("#run-list");
    const header = node("div", undefined, "run-row run-table-header");
    ["Run", "Date", "Samples", "Panel", "Pipeline", "Reference", "Status", "Progress", ""].forEach(label => {
      header.append(node("span", label));
    });
    const rows = filtered.map(run => {
      const row = node("div", undefined, `run-row${run.history_id === this.selectedRun ? " selected" : ""}`);
      row.dataset.historyId = run.history_id;
      row.tabIndex = 0;
      row.setAttribute("role", "button");
      row.setAttribute("aria-label", `Open run ${run.run_id || "unnamed"}`);
      row.setAttribute("aria-describedby", `run-stage-${run.history_id} run-progress-${run.history_id}`);
      const summary = run.summary;
      const values = [
        run.run_id || "Unnamed run", this.formatDate(run.created_at),
        summary?.sample_count ?? run.sample_count, run.panel, run.pipeline,
        run.reference_build || summary?.reference_build,
      ];
      values.forEach((fieldValue, index) => row.append(node(index === 0 ? "strong" : "span", value(fieldValue))));
      row.append(...this.runPreparationCells(run));
      const actions = node("div", undefined, "run-row-actions");
      if (run.index_status !== "complete") {
        const indexButton = node("button", "↻", "run-action run-icon-action");
        indexButton.title = run.index_status === "indexing" || run.index_status === "pending" ? "Indexing" : "Create variant index";
        indexButton.setAttribute("aria-label", indexButton.title);
        indexButton.disabled = run.index_status === "indexing" || run.index_status === "pending";
        indexButton.addEventListener("click", event => {
          event.stopPropagation();
          this.startIndex(run);
        });
        actions.append(indexButton);
      }
      if (run.index_status === "complete") {
        const prepare = node("button", "↻", "run-action run-icon-action");
        prepare.setAttribute("aria-label", "Recalculate Priority and ACMG");
        prepare.title = "Update Priority evidence and ACMG classifications or retry incomplete work";
        prepare.addEventListener("click", async event => {
          event.stopPropagation(); prepare.disabled = true;
          try {
            await this.request(`/runs/${encodeURIComponent(run.history_id)}/priority-evidence?retry=true`, {method: "POST"});
            this.pollIndex(run.history_id);
          } catch (error) { this.setStatus(error.message, true); prepare.disabled = false; }
        });
        actions.append(prepare);
        const enrich = node("button", "gnomAD", "run-action");
        enrich.title = "Retrieve missing gnomAD frequencies for all unique run alleles";
        enrich.addEventListener("click", async event => {
          event.stopPropagation(); enrich.disabled = true;
          try {
            await this.request(`/runs/${encodeURIComponent(run.history_id)}/gnomad-enrichment`, {method:"POST"});
            this.pollGnomadEnrichment(run.history_id);
          } catch (error) { this.setStatus(error.message, true); enrich.disabled = false; }
        });
        actions.append(enrich);
      }
      const infoButton = node("button", undefined, "run-action run-icon-action");
      const infoIcon = node("span", "i", "run-info-icon");
      infoIcon.setAttribute("aria-hidden", "true");
      infoButton.append(infoIcon);
      infoButton.title = "Tools and versions";
      infoButton.setAttribute("aria-label", `Tools and versions for ${run.run_id || "run"}`);
      infoButton.addEventListener("click", event => {
        event.stopPropagation();
        this.openToolsPanel(run.history_id, run.run_id);
      });
      actions.append(infoButton);
      row.append(actions);
      const select = () => this.activateRun(run);
      row.addEventListener("click", select);
      row.addEventListener("keydown", event => {
        if (event.key === "Enter" || event.key === " ") { event.preventDefault(); select(); }
      });
      return row;
    });
    list.replaceChildren(...(rows.length ? [header, ...rows] : [node("p", "No matching runs.", "empty")]));
  }

  activateRun(run) {
    if (run.index_status === "complete") {
      this.selectRun(run.history_id);
    } else if (run.index_status === "indexing" || run.index_status === "pending") {
      this.setStatus(`Indexing ${run.run_id}…`);
      this.pollIndex(run.history_id);
    } else {
      this.startIndex(run);
    }
  }

  formatDate(raw) {
    if (!raw) return "";
    const parsed = new Date(raw);
    if (Number.isNaN(parsed.getTime())) return String(raw);
    return new Intl.DateTimeFormat(undefined, {dateStyle: "medium", timeStyle: "short"}).format(parsed);
  }

  openArchivedRunPicker() {
    const random = globalThis.crypto?.randomUUID?.() || `${Date.now()}-${Math.random().toString(16).slice(2)}`;
    this.activePickerId = `archived-run-${random}`;
    const picker = this.getAttribute("file-picker-url") || "/static/file_picker.html";
    const separator = picker.includes("?") ? "&" : "?";
    const url = `${picker}${separator}step=postprocessing&pickerId=${encodeURIComponent(this.activePickerId)}`;
    const popup = window.open(url, "helper-archived-run-picker", "width=1050,height=720,resizable=yes,scrollbars=yes");
    if (!popup) this.setStatus("The file picker popup was blocked by the browser.", true);
    else this.setStatus("Select one or more VCF files for the archived run.");
  }

  handleArchivedRunFiles(event) {
    if (event.origin !== window.location.origin || !this.activePickerId) return;
    if (event.data?.type !== "helper-next-files-selected") return;
    const pickerId = this.activePickerId;
    this.activePickerId = null;
    const files = Array.isArray(event.data.files) ? event.data.files : [];
    this.renderArchivedRunDialog(pickerId, files);
  }

  renderArchivedRunDialog(pickerId, files) {
    const layer = this.shadowRoot.querySelector("#dialog-layer");
    const backdrop = node("div", undefined, "dialog-backdrop");
    const dialog = node("section", undefined, "archive-dialog");
    const heading = node("div", undefined, "dialog-heading");
    heading.append(node("div"), node("button", "×", "dialog-close"));
    heading.firstChild.append(node("h4", "Add archived run"), node("p", `${files.length} VCF file${files.length === 1 ? "" : "s"} selected`));
    heading.lastChild.setAttribute("aria-label", "Close archived run dialog");
    heading.lastChild.addEventListener("click", () => layer.replaceChildren());

    const fileList = node("ul", undefined, "selected-files");
    files.forEach(path => fileList.append(node("li", String(path).split(/[\\/]/).pop())));
    const form = node("form", undefined, "archive-form");
    form.innerHTML = `
      <label>Run name<input name="name" required placeholder="e.g. Run 2024-01"></label>
      <label>Reference build<select name="reference_build" required><option value="">Select…</option><option value="GRCh38">GRCh38</option><option value="GRCh37">GRCh37 / hg19</option></select></label>
      <label>Panel / notes<input name="panel" placeholder="Optional"></label>
      <p class="archive-note">The VCF files are linked without copying them. Keep the original files in their current location.</p>
      <p class="dialog-error" aria-live="polite"></p>
      <div class="dialog-actions"><button type="button" class="cancel-import">Cancel</button><button type="submit" class="primary">Create and index run</button></div>`;
    form.querySelector(".cancel-import").addEventListener("click", () => layer.replaceChildren());
    form.addEventListener("submit", event => this.createArchivedRun(event, pickerId, layer));
    dialog.append(heading, fileList, form);
    backdrop.append(dialog);
    backdrop.addEventListener("click", event => event.target === backdrop && layer.replaceChildren());
    layer.replaceChildren(backdrop);
    form.elements.name.focus();
  }

  async createArchivedRun(event, pickerId, layer) {
    event.preventDefault();
    const form = event.currentTarget;
    const submit = form.querySelector('button[type="submit"]');
    const errorNode = form.querySelector(".dialog-error");
    const data = new FormData(form);
    submit.disabled = true;
    errorNode.textContent = "";
    try {
      const payload = await this.request("/archived-runs", {
        method: "POST", headers: {"Content-Type": "application/json"},
        body: JSON.stringify({
          picker_id: pickerId, name: data.get("name"),
          reference_build: data.get("reference_build"), panel: data.get("panel"),
        }),
      });
      layer.replaceChildren();
      this.setStatus(`Indexing archived run ${payload.run_id}…`);
      await this.refreshRuns();
      this.pollIndex(payload.history_id);
    } catch (error) {
      errorNode.textContent = error.message;
      submit.disabled = false;
    }
  }

  async pollGnomadEnrichment(historyId) {
    try {
      const result = await this.request(`/runs/${encodeURIComponent(historyId)}/gnomad-enrichment`);
      this.setStatus(`gnomAD: ${result.status} · ${result.attempted || 0} alleles`, ["partial", "failed"].includes(result.status));
      if (result.status === "running") window.setTimeout(() => this.pollGnomadEnrichment(historyId), 1500);
      else { this.refreshRuns(); const workspace = this.workspaces.get(this.activeWorkspace); if (workspace) this.refreshVariantPriorities(workspace); }
    } catch (error) { this.setStatus(error.message, true); }
  }

  async startIndex(run) {
    this.setStatus(`Starting index for ${run.run_id}…`);
    try {
      await this.request(`/runs/${encodeURIComponent(run.history_id)}/index`, {method: "POST"});
      run.index_status = "indexing";
      this.renderRuns();
      this.pollIndex(run.history_id);
    } catch (error) { this.setStatus(error.message, true); }
  }

  updateRunProgress(historyId, status) {
    const run = this.runs.find(item => item.history_id === historyId);
    if (!run) return;
    const indexChanged = run.index_status !== status.status;
    run.index_status = status.status;
    run.priority_preparation = status.priority_preparation;
    if (indexChanged || this.shadowRoot.querySelector("#run-search").value.trim()) {
      this.renderRuns();
      return;
    }
    const row = this.shadowRoot.querySelector(`.run-row[data-history-id="${CSS.escape(historyId)}"]`);
    if (!row) return;
    const [stage, progress] = this.runPreparationCells(run);
    row.querySelector(".run-stage").replaceWith(stage);
    row.querySelector(".run-progress").replaceWith(progress);
  }

  async pollIndex(historyId, selectWhenReady = true) {
    const existing = this.runPolls.get(historyId);
    if (existing) {
      existing.selectWhenReady ||= selectWhenReady;
      return;
    }
    const poll = {selectWhenReady, controller: new AbortController()};
    const {signal} = poll.controller;
    this.runPolls.set(historyId, poll);
    try {
      let status;
      do {
        status = await this.request(`/runs/${encodeURIComponent(historyId)}/index-status`, {signal, cache: "no-store"});
        if (signal.aborted) return;
        this.updateRunProgress(historyId, status);
        if (!["indexing", "pending"].includes(status.status)) break;
        await this.waitForPriorityEvidence(signal);
      } while (!signal.aborted);
      if (signal.aborted) return;
      if (!poll.selectWhenReady) {
        if (status.status === "complete" && this.runs.find(run => run.history_id === historyId)?.summary == null) {
          await this.refreshRuns();
        }
        return;
      }
      await this.refreshRuns();
      if (status.status === "complete") {
        await this.selectRun(historyId);
        for (const workspace of this.workspaces.values()) {
          if (workspace.runId === historyId && workspace.initialized) this.refreshVariantPriorities(workspace);
        }
      }
      else this.setStatus(status.error || status.sources?.find(source => source.error)?.error || "Indexing failed", true);
    } catch (error) {
      if (!signal.aborted && poll.selectWhenReady) this.setStatus(error.message, true);
    } finally {
      if (this.runPolls.get(historyId) === poll) this.runPolls.delete(historyId);
    }
  }

  async selectRun(historyId, routeSampleId = null) {
    this.selectedRun = historyId;
    const selected = this.runs.find(run => run.history_id === historyId);
    this.shadowRoot.querySelector("#active-run-label").textContent = selected?.run_id || "Selected run";
    this.shadowRoot.querySelector("#run-drawer").open = false;
    this.renderRuns();
    this.setStatus("Loading samples…");
    try {
      // Indexing and the explicit Priority · ACMG action own preparation.
      // Selecting a run must not silently restart stale or completed work.
      const payload = await this.request(`/runs/${encodeURIComponent(historyId)}/samples`);
      this.samples = payload.samples || [];
      this.shadowRoot.querySelector("#sample-search").value = "";
      const currentWorkspace = this.workspaces.get(this.activeWorkspace);
      if (currentWorkspace?.runId !== historyId) {
        const sameRun = Array.from(this.workspaces.values()).filter(item => item.runId === historyId);
        this.activeWorkspace = sameRun.at(-1)?.key || null;
      }
      this.shadowRoot.querySelector("#sample-toolbar").hidden = false;
      this.shadowRoot.querySelector("#sample-count").textContent = `${this.samples.length} available`;
      this.renderSamples();
      this.renderTabs();
      this.renderWorkspace();
      this.setStatus(`${payload.run_id}: ${this.samples.length} sample${this.samples.length === 1 ? "" : "s"}`);
      if (routeSampleId !== null) {
        const sample = this.samples.find(item => item.sample_id === Number(routeSampleId));
        if (sample) await this.openSample(sample, false);
      } else {
        this.setRoute(historyId, null);
      }
    } catch (error) {
      this.samples = [];
      this.shadowRoot.querySelector("#sample-toolbar").hidden = true;
      this.renderSamples();
      this.setStatus(error.message, true);
    }
  }

  async openToolsPanel(identifier = this.selectedRun, runName = "") {
    if (!identifier) return;
    const layer = this.shadowRoot.querySelector("#dialog-layer");
    const backdrop = node("div", undefined, "dialog-backdrop");
    const dialog = node("section", undefined, "tools-dialog");
    const heading = node("div", undefined, "dialog-heading");
    heading.append(node("div"), node("button", "×", "dialog-close"));
    heading.firstChild.append(
      node("h4", "Analysis tools"),
      node("p", runName ? `${runName} · tools actually resolved for this run.` : "Tools actually resolved for this run."),
    );
    heading.lastChild.setAttribute("aria-label", "Close tools panel");
    heading.lastChild.addEventListener("click", () => layer.replaceChildren());
    const body = node("div", undefined, "tools-list");
    body.append(node("p", "Loading tools…", "loading"));
    dialog.append(heading, body);
    backdrop.append(dialog);
    backdrop.addEventListener("click", event => event.target === backdrop && layer.replaceChildren());
    layer.replaceChildren(backdrop);
    try {
      const payload = await this.request(`/runs/${encodeURIComponent(identifier)}/tools`);
      const cards = (payload.tools || []).map(tool => {
        const card = node("article", undefined, "tool-card");
        const toolHeading = node("div");
        toolHeading.append(node("strong", tool.name), node("span", tool.version || "version not recorded"));
        card.append(toolHeading);
        const uses = (tool.uses || []).map(use => `${use.step} · ${use.operation}`);
        if (uses.length) card.append(node("p", uses.join("; ")));
        return card;
      });
      body.replaceChildren(...(cards.length ? cards : [node("p", "No resolved tools were recorded for this run.", "empty")]));
    } catch (error) {
      body.replaceChildren(node("p", error.message, "inline-error"));
    }
  }

  toggleSamplePanel() {
    const panel = this.shadowRoot.querySelector("#sample-panel");
    const layout = this.shadowRoot.querySelector("#variant-layout");
    const toggle = this.shadowRoot.querySelector("#sample-panel-toggle");
    const icon = toggle.querySelector(".sample-toggle-icon");
    const collapsed = panel.classList.toggle("collapsed");
    layout.classList.toggle("samples-collapsed", collapsed);
    toggle.setAttribute("aria-expanded", String(!collapsed));
    toggle.title = collapsed ? "Show samples" : "Hide samples";
    icon.textContent = collapsed ? "›" : "‹";
  }

  renderSamples() {
    const strip = this.shadowRoot.querySelector("#sample-strip");
    const query = this.shadowRoot.querySelector("#sample-search").value.trim().toLowerCase();
    const filtered = this.samples.filter(sample => JSON.stringify(sample).toLowerCase().includes(query));
    const cards = filtered.map(sample => {
      const card = node("details", undefined, "sample-card");
      const title = node("summary", sample.display_name, "sample-card-title");
      title.title = sample.display_name;
      card.append(title);
      const body = node("div", undefined, "sample-card-body");
      const facts = node("dl");
      this.sampleFacts(sample).forEach(([label, fieldValue]) => {
        facts.append(node("dt", label), node("dd", value(fieldValue)));
      });
      const open = node("button", "Analyze variants", "open-sample");
      open.addEventListener("click", () => this.openSample(sample));
      body.append(facts, open);
      card.append(body);
      return card;
    });
    const emptyMessage = this.samples.length ? "No matching samples." : "No indexed samples in this run.";
    strip.replaceChildren(...(cards.length ? cards : [node("p", emptyMessage, "empty")]));
  }

  sampleFacts(sample) {
    const metadata = sample.metadata || {};
    const analysisType = metadata.analysis_type || "";
    const analysisId = metadata.analysis_id || metadata.sample_id || "";
    const fields = [
      ["ID", metadata.sample_id || metadata.analysis_id || sample.display_name],
      ["Family", analysisType === "family" ? analysisId : ""],
      ["Role", metadata.relationship || sample.role],
      ["Analysis", analysisType],
      ["Individual", metadata.individual_id],
      ["Sex", metadata.sex],
      ["Father", metadata.father],
      ["Mother", metadata.mother],
      ["Affected", metadata.affected],
      ["Control relation", metadata.control_relationship],
      ["Tissue / specimen", metadata.specimen_type || sample.specimen_type],
      ["Tumor purity", metadata.tumor_purity],
      ["Twin group", metadata.twin_group],
      ["Variants", sample.variant_count],
    ];
    return fields.filter(([, fieldValue]) => fieldValue !== null && fieldValue !== undefined && fieldValue !== "");
  }

  async openSample(sample, updateRoute = true) {
    const key = `${this.selectedRun}:${sample.sample_id}`;
    if (!this.workspaces.has(key)) {
      this.workspaces.set(key, {
        key, runId: this.selectedRun, sample, items: [], cursor: null,
        initialized: false, loading: false, error: "", detail: null, priorityExplanation: null,
        scrollTop: 0, scrollLeft: 0, filters: this.emptyFilters(), filtersOpen: false,
        sort: {key: "priority", direction: "desc"},
        filterOptions: null, filterOptionsLoading: false, panelAppSources: [],
        panelAppDraftSources: null, panelAppDraftGenes: null,
      });
    }
    this.activeWorkspace = key;
    this.renderTabs();
    this.renderWorkspace();
    if (updateRoute) this.setRoute(this.selectedRun, sample.sample_id);
    const workspace = this.workspaces.get(key);
    if (!workspace.initialized && !workspace.loading) await this.loadPage(workspace);
  }

  async openGeneWorkspace(sourceWorkspace, gene) {
    const normalizedGene = String(gene || "").trim();
    if (!normalizedGene) return;
    const key = `${sourceWorkspace.runId}:${sourceWorkspace.sample.sample_id}:gene:${normalizedGene.toUpperCase()}`;
    if (!this.workspaces.has(key)) {
      this.workspaces.set(key, {
        key, runId: sourceWorkspace.runId, sample: sourceWorkspace.sample, gene: normalizedGene,
        items: [], cursor: null, initialized: false, loading: false, error: "", detail: null,
        priorityExplanation: null,
        scrollTop: 0, scrollLeft: 0, filters: this.emptyFilters(), filtersOpen: false,
        sort: {key: "priority", direction: "desc"},
        filterOptions: null, filterOptionsLoading: false, panelAppSources: [],
        panelAppDraftSources: null, panelAppDraftGenes: null,
      });
    }
    this.activeWorkspace = key;
    this.renderTabs();
    this.renderWorkspace();
    this.setRoute(sourceWorkspace.runId, sourceWorkspace.sample.sample_id);
    const workspace = this.workspaces.get(key);
    if (!workspace.initialized && !workspace.loading && sourceWorkspace.allItems) {
      workspace.allItems = sourceWorkspace.allItems;
      for (const field of ["clinvarRevision", "clinvarSnapshot", "clinvarStatus", "geneContextWarning", "populationEvidenceUnavailable"]) {
        workspace[field] = sourceWorkspace[field];
      }
      workspace.initialized = true;
      this.updateFilteredVariants(workspace);
    }
    if (!workspace.initialized && !workspace.loading) await this.loadPage(workspace);
  }

  closeWorkspace(key) {
    const workspace = this.workspaces.get(key);
    workspace?.pageController?.abort();
    workspace?.focusVariantController?.abort();
    workspace?.detailController?.abort();
    workspace?.liftoverController?.abort();
    workspace?.gnomadFrequencyController?.abort();
    workspace?.carrierController?.abort();
    workspace?.carrierCountsController?.abort();
    workspace?.genePhenotypeController?.abort();
    workspace?.classificationController?.abort();
    window.clearTimeout(workspace?.genePhenotypeTimer);
    this.removeIgvBrowser(workspace);
    if (workspace?.clinicalFrame) workspace.clinicalFrame.src = "about:blank";
    this.workspaces.delete(key);
    if (this.activeWorkspace === key) {
      const sameRun = Array.from(this.workspaces.values()).filter(item => item.runId === this.selectedRun);
      this.activeWorkspace = sameRun.at(-1)?.key || null;
    }
    this.renderTabs();
    this.renderWorkspace();
    const active = this.workspaces.get(this.activeWorkspace);
    this.setRoute(active?.runId || this.selectedRun, active?.sample.sample_id || null);
  }

  moveWorkspace(sourceKey, targetKey, after = false) {
    const source = this.workspaces.get(sourceKey);
    const target = this.workspaces.get(targetKey);
    if (!source || !target || sourceKey === targetKey || source.runId !== target.runId) return;
    const entries = Array.from(this.workspaces).filter(([key]) => key !== sourceKey);
    const targetIndex = entries.findIndex(([key]) => key === targetKey);
    entries.splice(targetIndex + (after ? 1 : 0), 0, [sourceKey, source]);
    this.workspaces = new Map(entries);
    this.renderTabs();
  }

  renderTabs() {
    const tabs = this.shadowRoot.querySelector("#workspace-tabs");
    const elements = Array.from(this.workspaces.values())
      .filter(workspace => workspace.runId === this.selectedRun)
      .map(workspace => {
        const wrapper = node("div", undefined, `workspace-tab${workspace.key === this.activeWorkspace ? " active" : ""}`);
        const tabLabel = workspace.kind === "igv"
          ? `IGV · ${workspace.sample.display_name}`
          : workspace.kind === "clinical"
            ? `ClinVar · ${workspace.sample.display_name}`
            : (workspace.gene
            ? `${workspace.gene} · ${workspace.sample.display_name}` : workspace.sample.display_name);
        const select = node("button", tabLabel);
        wrapper.dataset.workspaceKey = workspace.key;
        wrapper.draggable = true;
        select.title = `${tabLabel} · Drag to reorder; Alt + Left/Right to move`;
        select.setAttribute("aria-keyshortcuts", "Alt+ArrowLeft Alt+ArrowRight");
        wrapper.addEventListener("dragstart", event => {
          this.draggedWorkspace = workspace.key;
          event.dataTransfer.effectAllowed = "move";
          event.dataTransfer.setData("text/plain", workspace.key);
          wrapper.classList.add("dragging");
        });
        const clearDropTargets = () => tabs.querySelectorAll(".workspace-tab").forEach(tab => {
          tab.classList.remove("drop-before", "drop-after");
        });
        wrapper.addEventListener("dragend", () => {
          this.draggedWorkspace = null;
          wrapper.classList.remove("dragging");
          clearDropTargets();
        });
        wrapper.addEventListener("dragover", event => {
          if (!this.draggedWorkspace || this.draggedWorkspace === workspace.key) return;
          event.preventDefault();
          event.dataTransfer.dropEffect = "move";
          clearDropTargets();
          const bounds = wrapper.getBoundingClientRect();
          wrapper.classList.add(event.clientX < bounds.left + bounds.width / 2 ? "drop-before" : "drop-after");
        });
        wrapper.addEventListener("dragleave", event => {
          if (!wrapper.contains(event.relatedTarget)) wrapper.classList.remove("drop-before", "drop-after");
        });
        wrapper.addEventListener("drop", event => {
          if (!this.draggedWorkspace) return;
          event.preventDefault();
          const bounds = wrapper.getBoundingClientRect();
          const sourceKey = this.draggedWorkspace;
          this.draggedWorkspace = null;
          clearDropTargets();
          this.moveWorkspace(sourceKey, workspace.key, event.clientX >= bounds.left + bounds.width / 2);
        });
        select.addEventListener("keydown", event => {
          if (!event.altKey || !["ArrowLeft", "ArrowRight"].includes(event.key)) return;
          event.preventDefault();
          const keys = Array.from(this.workspaces.values())
            .filter(item => item.runId === workspace.runId).map(item => item.key);
          const after = event.key === "ArrowRight";
          const targetKey = keys[keys.indexOf(workspace.key) + (after ? 1 : -1)];
          if (!targetKey) return;
          this.moveWorkspace(workspace.key, targetKey, after);
          Array.from(tabs.children).find(tab => tab.dataset.workspaceKey === workspace.key)?.querySelector("button").focus();
        });
        select.addEventListener("click", () => {
          this.activeWorkspace = workspace.key;
          this.renderTabs();
          this.renderWorkspace();
          if (workspace.kind !== "igv" && workspace.kind !== "clinical"
              && !workspace.initialized && !workspace.loading) {
            this.loadPage(workspace);
          }
          this.setRoute(
            workspace.runId, workspace.sample.sample_id,
            ["igv", "clinical"].includes(workspace.kind)
              ? {view: workspace.kind, variantId: workspace.variant?.variant_id} : {},
          );
        });
        const close = node("button", "×", "close-tab");
        close.setAttribute("aria-label", `Close ${tabLabel}`);
        close.addEventListener("click", () => this.closeWorkspace(workspace.key));
        wrapper.append(select, close);
        return wrapper;
      });
    tabs.replaceChildren(...elements);
  }

  async preparePriorityEvidence(workspace, controller) {
    while (true) {
      const result = await this.request(
        `/runs/${encodeURIComponent(workspace.runId)}/priority-evidence`,
        {signal: controller.signal, cache: "no-store"},
      );
      if (controller.signal.aborted || workspace.pageController !== controller) return;
      if (["queued", "running", "interrupted"].includes(result.status)) {
        this.pollIndex(workspace.runId, false);
      }
      if (result.gene_context) {
        workspace.geneContextWarning = result.gene_context.status !== "ready"
          ? "Gene-disease data unavailable"
          : result.gene_context.stale || result.gene_context.preparation_error
            ? "Gene-disease update unavailable; using installed data" : "";
      }
      const tableReady = result.status === "running" && result.phase === "TABLES"
        && result.table_preparation?.last_sample_id >= workspace.sample.sample_id;
      if (["complete", "partial"].includes(result.status) || tableReady) {
        workspace.populationEvidenceUnavailable = Object.entries(result.outcomes || {})
          .filter(([status]) => !["FOUND", "NOT_FOUND"].includes(status))
          .reduce((sum, [, count]) => sum + count, 0);
        return;
      }
      if (!["queued", "running", "interrupted"].includes(result.status)) {
        throw new Error(result.error || (result.status === "stale"
          ? "Prepared run evidence is outdated. Use the Priority · ACMG recalculation button (↻) in the run browser to update it."
          : "Use the Priority · ACMG recalculation button (↻) in the run browser to prepare evidence before opening samples."));
      }
      workspace.loadingMessage = result.phase === "TABLES"
        ? `Preparing sample tables… ${result.table_preparation?.attempted || 0} / ${result.table_preparation?.total || 0} samples`
        : result.phase === "ACMG"
        ? `Preparing run ACMG… ${result.acmg_preparation?.attempted || 0} / ${result.acmg_preparation?.total || 0} sample–variant pairs`
        : `Preparing run Priority evidence… ${result.attempted || 0} / ${result.total || 0} variants`;
      if (workspace.key === this.activeWorkspace) this.renderWorkspace();
      await this.waitForPriorityEvidence(controller.signal);
    }
  }

  waitForPriorityEvidence(signal) {
    return new Promise((resolve, reject) => {
      const abort = () => {
        clearTimeout(timer);
        signal.removeEventListener("abort", abort);
        reject(new DOMException("Aborted", "AbortError"));
      };
      const timer = setTimeout(() => { signal.removeEventListener("abort", abort); resolve(); }, 1500);
      signal.addEventListener("abort", abort, {once: true});
      if (signal.aborted) abort();
    });
  }

  async loadPage(workspace) {
    if (workspace.sample.paged_variants) return this.loadPreparedPage(workspace);
    if (workspace.loading || (workspace.initialized && !workspace.cursor)) return;
    workspace.loading = true;
    workspace.error = "";
    workspace.pageController?.abort();
    const controller = new AbortController();
    workspace.pageController = controller;
    workspace.items = [];
    workspace.allItems = null;
    workspace.carrierCountsController?.abort();
    workspace.carrierCountsController = null;
    workspace.carrierCounts?.clear();
    workspace.detailCache?.clear();
    workspace.initialized = false;
    workspace.cursor = null;
    workspace.priorityExplanation = null;
    workspace.loadingMessage = "Checking prepared run evidence…";
    this.renderWorkspace();
    const params = new URLSearchParams({limit: String(PAGE_SIZE), load_all: "true", compact: "true"});
    if (workspace.sort?.key) {
      params.set("sort_by", workspace.sort.key);
      params.set("sort_direction", workspace.sort.direction);
    }
    try {
      await this.preparePriorityEvidence(workspace, controller);
      if (controller.signal.aborted || workspace.pageController !== controller) return;
      workspace.loadingMessage = "Loading variants and Priority…";
      if (workspace.key === this.activeWorkspace) this.renderWorkspace();
      const payload = this.expandVariantTable(await this.request(
        `/runs/${encodeURIComponent(workspace.runId)}/samples/${workspace.sample.sample_id}/variants?${params}`,
        {signal: controller.signal, cache: "no-store"},
      ));
      if (controller.signal.aborted || workspace.pageController !== controller) return;
      if (payload.next_cursor) throw new Error("The server did not return all variants; reload the application.");
      const revision = JSON.stringify([payload.clinvar_snapshot_id, payload.clinvar_status]);
      if (workspace.clinvarRevision && workspace.clinvarRevision !== revision) {
        workspace.detailController?.abort(); workspace.detail = null;
        workspace.priorityExplanation = null; workspace.scrollTop = 0;
      }
      workspace.clinvarRevision = revision;
      workspace.clinvarSnapshot = payload.clinvar_snapshot_id;
      workspace.clinvarStatus = payload.clinvar_status;
      workspace.allItems = payload.items || [];
      this.updateFilteredVariants(workspace);
      if (workspace.detail && !workspace.detail.loading) {
        const current = workspace.items.find(item => String(item.variant_id) === String(workspace.detail.variant_id));
        if (current) Object.assign(workspace.detail, {priority: current.priority, tableItem: current});
        else workspace.detail = null;
      }
      workspace.cursor = null;
      workspace.initialized = true;
    } catch (error) {
      if (error.name !== "AbortError" && workspace.pageController === controller) workspace.error = error.message;
    } finally {
      if (workspace.pageController === controller) {
        workspace.loading = false;
        if (workspace.key === this.activeWorkspace) this.renderWorkspace();
      }
    }
  }

  preparedPageParams(workspace, cursor) {
    const filters = {...this.emptyFilters(), ...workspace.filters};
    const params = new URLSearchParams({limit: String(PAGE_SIZE), compact: "true", prepared: "true"});
    const values = {
      cursor, gene: workspace.gene, genes: workspace.gene ? [] : filters.genes,
      max_af: filters.maxAf, population_frequency: filters.populationFrequency, include_missing_af: filters.includeMissingAf,
      consequences: filters.consequences, clinical_significances: filters.clinicalSignificances,
      inheritance_candidates: filters.inheritanceCandidates, family_evidence: filters.familyEvidence, family_pattern: filters.familyPattern,
      priority_classes: filters.priorityClasses, min_priority: filters.minPriority, max_priority: filters.maxPriority,
      filter_mode: filters.filterMode, filter_statuses: filters.filterStatuses, min_depth: filters.minDepth,
      min_vaf: filters.minVaf, min_quality: filters.minQuality, sort_by: workspace.sort?.key, sort_direction: workspace.sort?.direction,
    };
    for (const [key, value] of Object.entries(values)) {
      if (value !== undefined && value !== null && String(value) !== "") params.set(key, String(value));
    }
    return params;
  }

  async loadPreparedPage(workspace, cursor = null) {
    workspace.pageController?.abort();
    const controller = new AbortController();
    workspace.pageController = controller;
    workspace.loading = true;
    workspace.error = "";
    workspace.loadingMessage = workspace.initialized ? "Loading variant page…" : "Checking prepared run evidence…";
    if (workspace.key === this.activeWorkspace) this.renderWorkspace();
    const superseded = () => controller.signal.aborted || workspace.pageController !== controller;
    try {
      if (!workspace.initialized) await this.preparePriorityEvidence(workspace, controller);
      if (superseded()) return;
      const params = this.preparedPageParams(workspace, cursor);
      let resource = `/runs/${encodeURIComponent(workspace.runId)}/samples/${workspace.sample.sample_id}/variants`;
      const requestOptions = {signal: controller.signal, cache: "no-store"};
      if (params.get("genes") && params.toString().length > 4096) {
        resource += "/prepared-page";
        requestOptions.method = "POST";
        requestOptions.headers = {"Content-Type": "application/json"};
        requestOptions.body = JSON.stringify({genes: params.get("genes").split(",")});
        params.delete("genes");
      }
      const payload = this.expandVariantTable(await this.request(
        `${resource}?${params}`, requestOptions,
      ));
      if (superseded()) return;
      workspace.clinvarRevision = JSON.stringify([payload.clinvar_snapshot_id, payload.clinvar_status]);
      workspace.clinvarSnapshot = payload.clinvar_snapshot_id;
      workspace.clinvarStatus = payload.clinvar_status;
      workspace.items = payload.items || [];
      workspace.cursor = payload.next_cursor;
      workspace.previousCursor = payload.previous_cursor;
      workspace.pageOffset = payload.page_offset || 0;
      workspace.pinnedVariantId = null;
      workspace.priorityExplanation = null;
      workspace.scrollTop = 0;
      workspace.initialized = true;
      const selected = workspace.items.find(item => item.variant_id === workspace.detail?.variant_id);
      if (selected) Object.assign(workspace.detail, {priority: selected.priority, tableItem: selected});
    } catch (error) {
      if (superseded() || error.name === "AbortError") return;
      if (cursor && error.message === "Prepared variant page changed. Reload the first page.") {
        return this.loadPreparedPage(workspace);
      }
      workspace.error = error.message;
    } finally {
      if (!superseded()) {
        workspace.loading = false;
        if (workspace.key === this.activeWorkspace) this.renderWorkspace();
      }
    }
  }

  emptyFilters() {
    return {
      genes: [], maxAf: "", populationFrequency: "MAX_AF", includeMissingAf: true, consequences: [],
      clinicalSignificances: [], inheritanceCandidates: [], familyEvidence: [],
      familyPattern: [],
      priorityClasses: [], minPriority: "", maxPriority: "",
      filterMode: "all", filterStatuses: [],
      minDepth: "", minVaf: "", minQuality: "",
    };
  }

  activeFilterCount(workspace) {
    const filters = workspace.filters || this.emptyFilters();
    return [filters.genes.length, filters.maxAf !== "", filters.consequences.length,
      filters.clinicalSignificances.length, filters.inheritanceCandidates.length,
      filters.familyEvidence.length, (filters.familyPattern || []).length, filters.priorityClasses.length,
      filters.minPriority !== "" || filters.maxPriority !== "",
      filters.filterMode !== "all", filters.minDepth !== "",
      filters.minVaf !== "", filters.minQuality !== ""].filter(Boolean).length;
  }

  async loadFilterOptions(workspace) {
    if (workspace.filterOptions || workspace.filterOptionsLoading) return;
    workspace.filterOptionsLoading = true;
    try {
      workspace.filterOptions = await this.request(
        `/runs/${encodeURIComponent(workspace.runId)}/samples/${workspace.sample.sample_id}/filter-options`,
      );
    } catch (error) {
      workspace.filterOptionsError = error.message;
    } finally {
      workspace.filterOptionsLoading = false;
      if (workspace.key === this.activeWorkspace && workspace.filtersOpen) this.renderWorkspace();
    }
  }

  filterChoiceGroup(title, name, options, selected) {
    const field = node("fieldset", undefined, "filter-field filter-choice-field");
    field.append(node("legend", title));
    const choices = node("div", undefined, "filter-choices");
    if (!options.length) choices.append(node("span", "No values available", "filter-empty"));
    options.forEach(option => {
      const label = node("label");
      const input = document.createElement("input");
      input.type = "checkbox";
      input.name = name;
      input.value = option;
      input.checked = selected.includes(option);
      const displayLabels = {
        het: "Heterozygous", hom_alt: "Homozygous alternate", unknown: "Unknown",
        compound: "Possible compound het", recessive: "Recessive (hom-alt)",
        dominant: "Dominant (het)", x_linked: "X-linked", y_linked: "Y-linked",
        mitochondrial: "Maternal (mitochondrial)",
        de_novo: "De novo (absent in both parents)",
        father_only: "Present only in father", mother_only: "Present only in mother",
        both_parents: "Present in both parents",
        parental_compound: "Parental compound (one variant per parent)",
        pathogenic: "Pathogenic", likely_pathogenic: "Likely pathogenic",
        uncertain_significance: "VUS", likely_benign: "Likely benign", benign: "Benign",
        __not_reported__: "Not reported",
        P1: "P1 · 75–100", P2: "P2 · 50–74", P3: "P3 · 25–49", P4: "P4 · 0–24",
      };
      label.append(input, document.createTextNode(displayLabels[option] || option.replaceAll("_", " ")));
      choices.append(label);
    });
    field.append(choices);
    return field;
  }

  familyMembers(workspace) {
    const current = workspace.sample;
    const metadata = current.metadata || {};
    const familyId = String(metadata.analysis_id || "").trim().toLowerCase();
    const expectedParents = new Set(
      [metadata.father, metadata.mother].map(item => String(item || "").trim().toLowerCase()).filter(Boolean),
    );
    const members = this.samples.filter(sample => {
      if (sample.sample_id === current.sample_id) return true;
      const candidate = sample.metadata || {};
      const candidateFamily = String(candidate.analysis_id || "").trim().toLowerCase();
      const identifiers = [
        sample.display_name, candidate.sample_name, candidate.individual_id,
      ].map(item => String(item || "").trim().toLowerCase());
      return (familyId && candidateFamily === familyId)
        || identifiers.some(identifier => expectedParents.has(identifier));
    }).map(sample => {
      const candidate = sample.metadata || {};
      const relationship = String(
        candidate.relationship || sample.role
        || (sample.sample_id === current.sample_id ? "proband" : "relative"),
      ).trim().toLowerCase();
      return {
        ...sample, relationship,
        sex: String(candidate.sex || "unknown").trim().toLowerCase(),
        affected: ["affected", "yes", "true", "1"].includes(
          String(candidate.affected || "").trim().toLowerCase(),
        ),
      };
    });
    const order = {father: 0, mother: 1, proband: 2, sibling: 3, brother: 3, sister: 3};
    return members.sort((left, right) => (
      (order[left.relationship] ?? 10) - (order[right.relationship] ?? 10)
      || String(left.display_name).localeCompare(String(right.display_name))
    ));
  }

  isFamilyAnalysis(workspace) {
    const metadata = workspace.sample?.metadata || {};
    const analysisType = String(metadata.analysis_type || "").trim().toLowerCase();
    if (analysisType) return analysisType === "family";
    return Boolean(
      metadata.father || metadata.mother
      || ["proband", "father", "mother", "sibling", "brother", "sister"].includes(
        String(metadata.relationship || workspace.sample?.role || "").trim().toLowerCase(),
      )
      || this.familyMembers(workspace).length > 1
    );
  }

  familyPedigreeFilter(workspace, selectedPatterns = []) {
    const field = node("fieldset", undefined, "filter-field pedigree-filter");
    field.append(node("legend", "Pedigree segregation"));
    const members = this.familyMembers(workspace);
    if (!members.length) {
      field.append(node("span", "No family members are available.", "filter-empty"));
      return field;
    }
    const selected = new Map(selectedPatterns.map(item => String(item).split(":")));
    const diagram = node("div", undefined, "pedigree-diagram");
    const parents = members.filter(member => ["father", "mother"].includes(member.relationship));
    const children = members.filter(member => !["father", "mother"].includes(member.relationship));
    const makeGeneration = (items, className) => {
      const generation = node("div", undefined, `pedigree-generation ${className}`);
      items.forEach(member => generation.append(this.pedigreeMemberControl(member, selected)));
      return generation;
    };
    if (parents.length) diagram.append(makeGeneration(parents, "pedigree-parents"));
    if (parents.length && children.length) diagram.append(node("div", undefined, "pedigree-descent"));
    if (children.length) diagram.append(makeGeneration(
      children, `pedigree-children${parents.length ? "" : " pedigree-single-generation"}`,
    ));
    const legend = node("div", undefined, "pedigree-state-legend");
    [["present", "+", "Must carry"], ["absent", "−", "Must not carry"], ["ignore", "○", "Ignore"]]
      .forEach(([state, marker, label]) => {
        const item = node("span", undefined, `pedigree-legend-item ${state}`);
        item.append(node("b", marker), document.createTextNode(label));
        legend.append(item);
      });
    field.append(diagram, legend, node(
      "small", "Click each subject to cycle: must carry → must not carry → ignore.",
    ));
    return field;
  }

  pedigreeMemberControl(member, selected) {
    const states = ["ignore", "present", "absent"];
    let state = selected.get(String(member.sample_id)) || "ignore";
    if (!states.includes(state)) state = "ignore";
    const wrapper = node(
      "div", undefined,
      `pedigree-member${member.relationship === "proband" ? " proband" : ""}`,
    );
    const button = node("button", undefined, "pedigree-member-button");
    button.type = "button";
    const symbolSex = member.sex.startsWith("m") ? "male"
      : (member.sex.startsWith("f") ? "female" : "unknown");
    const symbol = node(
      "span", undefined,
      `pedigree-symbol ${symbolSex}${member.affected ? " affected" : ""}`,
    );
    const marker = node("span", undefined, "pedigree-state-marker");
    const name = node("span", member.display_name || member.sample_key, "pedigree-member-name");
    const relationship = node("small", member.relationship || "relative", "pedigree-member-role");
    const hidden = document.createElement("input");
    hidden.type = "hidden";
    hidden.name = "familyPattern";
    const stateLabels = {
      ignore: "ignored", present: "must carry the variant", absent: "must not carry the variant",
    };
    const update = () => {
      button.dataset.state = state;
      marker.textContent = {ignore: "○", present: "+", absent: "−"}[state];
      hidden.value = `${member.sample_id}:${state}`;
      hidden.disabled = state === "ignore";
      button.title = `${member.display_name}: ${stateLabels[state]}. Click to change.`;
      button.setAttribute("aria-label", button.title);
    };
    button.append(symbol, marker, name, relationship);
    button.addEventListener("click", () => {
      state = states[(states.indexOf(state) + 1) % states.length];
      update();
    });
    update();
    wrapper.append(button, hidden);
    return wrapper;
  }

  renderFilterPanel(workspace) {
    const filters = workspace.filters || this.emptyFilters();
    const options = workspace.filterOptions || {
      consequences: [], clinical_significances: [], population_frequencies: ["MAX_AF"],
      filter_statuses: [],
    };
    const form = node("form", undefined, "variant-filter-panel");
    form.addEventListener("submit", event => {
      event.preventDefault();
      this.applyFilters(workspace, form);
    });
    const heading = node("div", undefined, "filter-panel-heading");
    heading.append(
      node("div", undefined, "filter-panel-title"),
      node("span", "Filter the complete loaded sample. Priority scores stay unchanged.", "filter-help"),
    );
    heading.firstChild.append(node("strong", "Variant filters"), node("small", "Combine criteria with AND"));
    form.append(heading);

    const interpretation = node("section", undefined, "filter-section");
    const interpretationHeading = node("div", undefined, "filter-section-heading");
    interpretationHeading.append(
      node("h5", "Variant interpretation"),
      node("p", "Prioritize variants by gene context, population frequency and predicted consequence."),
    );
    interpretation.append(interpretationHeading);
    const interpretationGrid = node("div", undefined, "filter-section-grid interpretation-grid");
    const genes = node("label", undefined, "filter-field filter-genes");
    const geneLabel = node("span", undefined, "filter-label-row");
    geneLabel.append(node("strong", workspace.gene ? `Gene locked to ${workspace.gene}` : "Genes"));
    const panelAppButton = node("button", "Browse gene panels", "panelapp-open");
    panelAppButton.type = "button";
    panelAppButton.disabled = Boolean(workspace.gene);
    geneLabel.append(panelAppButton);
    genes.append(geneLabel);
    const textarea = document.createElement("textarea");
    textarea.name = "genes";
    textarea.rows = 4;
    textarea.placeholder = "BRCA1, BRCA2, TP53\nOne symbol per line or comma-separated";
    textarea.value = workspace.gene
      ? workspace.gene : (workspace.panelAppDraftGenes ?? filters.genes).join("\n");
    textarea.disabled = Boolean(workspace.gene);
    const panelAppSources = node("div", undefined, "panelapp-sources");
    this.renderPanelAppSources(
      panelAppSources, workspace.panelAppDraftSources ?? workspace.panelAppSources ?? [],
      source => this.removePanelSource(workspace, textarea, panelAppSources, source),
    );
    genes.append(textarea, panelAppSources);
    panelAppButton.addEventListener("click", () => this.openPanelAppDialog(workspace, textarea, panelAppSources));
    const frequency = node("div", undefined, "filter-field");
    frequency.append(node("span", "Population frequency"));
    const population = document.createElement("select");
    population.name = "populationFrequency";
    const populationLabels = {
      MAX_AF: "Maximum across populations", AF: "Overall AF", AFR_AF: "African/African American",
      AMR_AF: "Admixed American", EAS_AF: "East Asian", EUR_AF: "European",
      NFE_AF: "Non-Finnish European", FIN_AF: "Finnish", SAS_AF: "South Asian",
      ASJ_AF: "Ashkenazi Jewish", AMI_AF: "Amish", MID_AF: "Middle Eastern", OTH_AF: "Other",
    };
    const populationOptions = options.population_frequencies?.length ? options.population_frequencies : ["MAX_AF"];
    populationOptions.forEach(field => {
      const option = document.createElement("option");
      option.value = field;
      option.textContent = populationLabels[field] || field.replaceAll("_", " ");
      option.selected = filters.populationFrequency === field;
      population.append(option);
    });
    const af = document.createElement("input");
    af.name = "maxAf"; af.type = "number"; af.min = "0"; af.max = "1"; af.step = "any";
    af.placeholder = "Maximum MAF, e.g. 0.01"; af.value = filters.maxAf;
    const missingLabel = node("label", undefined, "inline-check");
    const missing = document.createElement("input");
    missing.type = "checkbox"; missing.name = "includeMissingAf"; missing.checked = filters.includeMissingAf;
    missingLabel.append(missing, document.createTextNode("Keep variants with AF not reported"));
    frequency.append(population, af, missingLabel);
    interpretationGrid.append(frequency);

    const priorityFilter = node("fieldset", undefined, "filter-field priority-filter");
    priorityFilter.append(node("legend", "Priority"));
    const priorityBody = node("div", undefined, "priority-filter-body");
    const priorityClasses = this.filterChoiceGroup(
      "Class", "priorityClass", ["P1", "P2", "P3", "P4"], filters.priorityClasses,
    ).lastChild;
    priorityClasses.classList.add("priority-class-choices");
    const priorityRange = node("div", undefined, "priority-range");
    [["minPriority", "From", filters.minPriority], ["maxPriority", "To", filters.maxPriority]]
      .forEach(([name, labelText, current]) => {
        const label = node("label");
        label.append(node("span", labelText));
        const input = document.createElement("input");
        input.type = "number"; input.name = name; input.min = "0"; input.max = "100";
        input.step = "1"; input.placeholder = name === "minPriority" ? "0" : "100";
        input.value = current;
        label.append(input);
        priorityRange.append(label);
      });
    priorityBody.append(priorityClasses, priorityRange);
    priorityFilter.append(priorityBody);
    interpretationGrid.append(priorityFilter);

    interpretationGrid.append(this.filterChoiceGroup(
      "Consequence", "consequence", options.consequences, filters.consequences,
    ));
    interpretationGrid.append(this.filterChoiceGroup(
      "ClinVar", "clinicalSignificance", options.clinical_significances, filters.clinicalSignificances,
    ));
    interpretationGrid.append(this.filterChoiceGroup(
      "Inheritance candidate", "inheritanceCandidate",
      ["compound", "recessive", "dominant", "x_linked", "y_linked", "mitochondrial"], filters.inheritanceCandidates,
    ));
    interpretation.append(interpretationGrid);
    form.append(interpretation);

    const sampleEvidence = node("section", undefined, "filter-section sample-evidence-section");
    const evidenceHeading = node("div", undefined, "filter-section-heading");
    evidenceHeading.append(
      node("h5", "Sample evidence"),
      node("p", "Filter using genotype and call-level evidence observed in this sample."),
    );
    sampleEvidence.append(evidenceHeading);
    const evidenceGrid = node("div", undefined, "filter-section-grid evidence-grid");

    const siteFilter = node("fieldset", undefined, "filter-field filter-site-status");
    siteFilter.append(node("legend", "VCF FILTER"));
    const mode = document.createElement("select");
    mode.name = "filterMode";
    [
      ["all", "PASS and filtered"],
      ["pass", "PASS only"],
      ["selected", "Only selected FILTER flags"],
      ["exclude", "Exclude selected FILTER flags"],
    ]
      .forEach(([optionValue, label]) => {
        const option = document.createElement("option");
        option.value = optionValue; option.textContent = label; option.selected = filters.filterMode === optionValue;
        mode.append(option);
      });
    siteFilter.append(mode, this.filterChoiceGroup(
      "FILTER flags", "filterStatus", options.filter_statuses, filters.filterStatuses,
    ).lastChild);
    evidenceGrid.append(siteFilter);

    const evidence = node("div", undefined, "filter-field filter-evidence");
    evidence.append(node("span", "Call thresholds"));
    const thresholdGrid = node("div", undefined, "call-threshold-grid");
    [
      ["minDepth", "DP", filters.minDepth, "1", "Minimum total read depth"],
      ["minVaf", "VAF", filters.minVaf, "any", "Minimum variant allele fraction", "1"],
      ["minQuality", "QUAL", filters.minQuality, "any", "Minimum variant quality"],
    ].forEach(([name, label, current, step, description, maximum]) => {
      const control = node("label", undefined, "call-threshold-control");
      control.title = description;
      control.append(node("span", label));
      const input = document.createElement("input");
      input.type = "number"; input.min = "0";
      input.step = step; input.name = name;
      input.placeholder = "min"; input.value = current;
      input.setAttribute("aria-label", description);
      if (maximum) input.max = maximum;
      control.append(input);
      thresholdGrid.append(control);
    });
    evidence.append(thresholdGrid);
    evidenceGrid.append(evidence);
    sampleEvidence.append(evidenceGrid);

    const familyEvidence = node("section", undefined, "filter-section family-evidence-section");
    const familyEvidenceHeading = node("div", undefined, "filter-section-heading");
    familyEvidenceHeading.append(
      node("h5", "Family evidence"),
      node("p", "Compare the proband with all indexed family members."),
    );
    const familyEvidenceLayout = node("div", undefined, "family-evidence-layout");
    familyEvidenceLayout.append(
      this.filterChoiceGroup(
        "Parental origin", "familyEvidence",
        ["de_novo", "father_only", "mother_only", "both_parents", "parental_compound"],
        filters.familyEvidence,
      ),
      this.familyPedigreeFilter(workspace, filters.familyPattern || []),
    );
    familyEvidence.append(familyEvidenceHeading, familyEvidenceLayout);

    const genePanel = node("section", undefined, "filter-section gene-panel-section");
    const genePanelHeading = node("div", undefined, "filter-section-heading");
    genePanelHeading.append(
      node("h5", "Interesting gene panel"),
      node("p", "Paste gene symbols or import a curated panel."),
    );
    genePanel.append(genePanelHeading, genes);
    const lowerGrid = node("div", undefined, "filter-lower-grid");
    if (this.isFamilyAnalysis(workspace)) {
      lowerGrid.append(sampleEvidence, familyEvidence, genePanel);
    } else {
      lowerGrid.classList.add("without-family");
      lowerGrid.append(sampleEvidence, genePanel);
    }
    form.append(lowerGrid);
    if (workspace.filterOptionsLoading) form.append(node("p", "Loading available annotations and FILTER flags…", "filter-message"));
    if (workspace.filterOptionsError) form.append(node("p", workspace.filterOptionsError, "inline-error"));
    const actions = node("div", undefined, "filter-actions");
    const clear = node("button", "Clear filters");
    clear.type = "button";
    clear.addEventListener("click", () => this.resetFilters(workspace));
    const apply = node("button", "Apply filters", "primary");
    apply.type = "submit";
    actions.append(clear, apply);
    form.append(actions);
    return form;
  }

  renderPanelAppSources(host, sources, onRemove) {
    const badges = (sources || []).map(source => {
      const provider = source.source === "acmg" ? "ACMG SF" : "PanelApp";
      const badge = node("a", `${provider} · ${source.name} · ${source.evidence}`, "panelapp-source");
      badge.href = source.source_url || `https://panelapp.genomicsengland.co.uk/panels/${source.id}/`;
      badge.target = "_blank";
      badge.rel = "noopener noreferrer";
      badge.title = `${source.gene_count} genes imported from ${provider}`;
      const item = node("span", undefined, "panelapp-source-item");
      item.append(badge);
      if (onRemove) {
        const remove = node("button", "🗑", "panelapp-source-remove");
        remove.type = "button";
        remove.title = `Remove ${source.name}`;
        remove.setAttribute("aria-label", `Remove ${source.name}`);
        remove.addEventListener("click", () => onRemove(source));
        item.append(remove);
      }
      return item;
    });
    host.replaceChildren(...badges);
    host.hidden = !badges.length;
  }

  removePanelSource(workspace, textarea, sourceHost, source) {
    const sourceKey = item => `${item.source || "panelapp"}:${item.id}`;
    const current = workspace.panelAppDraftSources ?? workspace.panelAppSources ?? [];
    const remaining = current.filter(item => sourceKey(item) !== sourceKey(source));
    const retainedPanelGenes = new Set(remaining.flatMap(item => item.imported_genes || []));
    const removableGenes = new Set((source.imported_genes || []).filter(gene => !retainedPanelGenes.has(gene)));
    const genes = textarea.value.split(/[,;\s]+/).map(item => item.trim()).filter(Boolean)
      .filter(gene => !removableGenes.has(gene));
    textarea.value = genes.join("\n");
    workspace.panelAppDraftGenes = genes;
    workspace.panelAppDraftSources = remaining;
    this.renderPanelAppSources(
      sourceHost, remaining,
      item => this.removePanelSource(workspace, textarea, sourceHost, item),
    );
  }

  openPanelAppDialog(workspace, textarea, sourceHost) {
    const layer = this.shadowRoot.querySelector("#dialog-layer");
    const backdrop = node("div", undefined, "dialog-backdrop");
    const dialog = node("section", undefined, "panelapp-dialog");
    const closeDialog = () => backdrop.remove();
    const heading = node("div", undefined, "dialog-heading");
    const headingText = node("div");
    headingText.append(
      node("h4", "Gene panel catalogue"),
      node("p", "Browse local PanelApp data and versioned ACMG Secondary Findings lists."),
    );
    const close = node("button", "×", "dialog-close");
    close.type = "button";
    close.setAttribute("aria-label", "Close gene panel catalogue");
    close.addEventListener("click", closeDialog);
    heading.append(headingText, close);
    const searchForm = node("div", undefined, "panelapp-search");
    const searchInput = document.createElement("input");
    searchInput.type = "search";
    searchInput.placeholder = "Filter by panel, ID, indication or disease group";
    searchInput.setAttribute("aria-label", "Filter gene panels");
    const sourceSelect = document.createElement("select");
    sourceSelect.setAttribute("aria-label", "Filter panels by source");
    [["all", "All sources"], ["panelapp", "PanelApp"], ["acmg", "ACMG SF"]].forEach(([value, label]) => {
      const option = document.createElement("option");
      option.value = value; option.textContent = label; sourceSelect.append(option);
    });
    const syncButton = node("button", "Sync PanelApp");
    syncButton.type = "button";
    searchForm.append(searchInput, sourceSelect, syncButton);
    const status = node("p", "Loading the local catalogue…", "panelapp-status");
    const results = node("div", undefined, "panelapp-results");
    const preview = node("div", undefined, "panelapp-preview");
    dialog.append(heading, searchForm, status, results, preview);
    backdrop.append(dialog);
    layer.replaceChildren(backdrop);
    backdrop.addEventListener("click", event => {
      if (event.target === backdrop) closeDialog();
    });
    let catalogue = [];
    let catalogueMetadata = {};
    const renderCatalogue = () => {
      const query = searchInput.value.trim().toLocaleLowerCase();
      const source = sourceSelect.value;
      const panels = catalogue.filter(panel => {
        if (source !== "all" && panel.source !== source) return false;
        if (!query) return true;
        const searchable = [panel.id, panel.name, panel.disease_group, panel.disease_sub_group,
          ...(panel.relevant_disorders || [])].join(" ").toLocaleLowerCase();
        return searchable.includes(query);
      });
      status.classList.remove("error");
      const syncNote = catalogueMetadata.synced_at
        ? ` PanelApp cache: ${new Date(catalogueMetadata.synced_at).toLocaleString()}.`
        : " PanelApp cache not yet available; use Sync PanelApp when the service permits.";
      status.textContent = `${panels.length} of ${catalogue.length} panels shown.${syncNote}`;
      if (catalogueMetadata.warning) status.textContent += ` ${catalogueMetadata.warning}`;
      results.replaceChildren(...panels.map(panel => {
        const card = node("button", undefined, "panelapp-result");
        card.type = "button";
        const title = node("span", undefined, "panelapp-result-title");
        const badges = node("span", undefined, "panelapp-result-badges");
        badges.append(node("span", panel.source === "acmg" ? "ACMG SF" : "PanelApp", `panel-source ${panel.source}`));
        if (panel.current) badges.append(node("span", "Current", "panel-current"));
        const identity = panel.source === "acmg" ? `v${panel.version} · ${panel.version_created}` : `ID ${panel.id} · v${panel.version}`;
        title.append(node("strong", panel.name), node("span", identity));
        const summary = node("small", [panel.disease_group, `${panel.gene_count} genes`].filter(Boolean).join(" · "));
        card.append(title, badges, summary);
        card.addEventListener("click", () => this.loadPanelAppPreview(
          workspace, panel, textarea, sourceHost, preview, status, closeDialog,
        ));
        return card;
      }));
      if (!panels.length) results.append(node("p", "No panels match the current filters.", "panelapp-empty"));
    };
    const loadCatalogue = async () => {
      try {
        const payload = await this.request("/knowledge/gene-panels");
        catalogue = payload.panels || [];
        catalogueMetadata = payload;
        renderCatalogue();
      } catch (error) {
        status.textContent = error.message;
        status.classList.add("error");
      }
    };
    searchInput.addEventListener("input", renderCatalogue);
    sourceSelect.addEventListener("change", renderCatalogue);
    syncButton.addEventListener("click", async () => {
      syncButton.disabled = true;
      status.classList.remove("error");
      status.textContent = "Synchronizing the PanelApp catalogue…";
      try {
        await this.request("/knowledge/gene-panels/sync", {method: "POST"});
        await loadCatalogue();
      } catch (error) {
        status.textContent = `${error.message} The existing local catalogue remains available.`;
        status.classList.add("error");
      } finally {
        syncButton.disabled = false;
      }
    });
    loadCatalogue();
    window.requestAnimationFrame(() => searchInput.focus());
  }

  async loadPanelAppPreview(workspace, panel, textarea, sourceHost, preview, status, closeDialog) {
    status.classList.remove("error");
    status.textContent = `Loading ${panel.name}…`;
    preview.replaceChildren();
    try {
      const detail = await this.request(`/knowledge/gene-panels/${encodeURIComponent(panel.source)}/${encodeURIComponent(panel.id)}`);
      const isAcmg = panel.source === "acmg";
      status.textContent = isAcmg ? "Review the version before importing." : "Review the evidence level before importing.";
      const card = node("section", undefined, "panelapp-preview-card");
      const title = node("div", undefined, "panelapp-preview-heading");
      const identity = isAcmg
        ? `ACMG SF version ${detail.version} · ${detail.current ? "current" : "previous"}`
        : `PanelApp ID ${detail.id} · version ${detail.version}`;
      title.append(node("strong", detail.name), node("span", identity));
      const counts = node("div", undefined, "panelapp-confidence-counts");
      const countGroups = isAcmg ? [["all", "All genes"]] : [["green", "Green"], ["amber", "Amber"], ["red", "Red"]];
      countGroups.forEach(([key, label]) => {
        counts.append(node("span", `${label}: ${detail.gene_counts?.[key] || 0}`, key));
      });
      const controls = node("div", undefined, "panelapp-import-controls");
      let evidence;
      if (!isAcmg) {
        const evidenceLabel = node("label", "Evidence level");
        evidence = document.createElement("select");
        [["green", "Green only"], ["green_amber", "Green + Amber"]].forEach(([entryValue, label]) => {
          const option = document.createElement("option");
          option.value = entryValue; option.textContent = label; evidence.append(option);
        });
        evidenceLabel.append(evidence);
        controls.append(evidenceLabel);
      }
      const modeLabel = node("label", "Import mode");
      const mode = document.createElement("select");
      [["replace", "Replace current list"], ["merge", "Merge with current list"]].forEach(([entryValue, label]) => {
        const option = document.createElement("option");
        option.value = entryValue; option.textContent = label; mode.append(option);
      });
      modeLabel.append(mode);
      const importButton = node("button", "Import genes", "primary");
      importButton.type = "button";
      importButton.addEventListener("click", () => {
        const imported = isAcmg ? [...(detail.genes?.all || [])] : [...(detail.genes?.green || [])];
        if (!isAcmg && evidence.value === "green_amber") imported.push(...(detail.genes?.amber || []));
        const current = textarea.value.split(/[,;\s]+/).map(item => item.trim()).filter(Boolean);
        const next = mode.value === "merge" ? Array.from(new Set([...current, ...imported])) : Array.from(new Set(imported));
        if (next.length > 5000) {
          status.textContent = "The combined list exceeds the 5,000 gene limit.";
          status.classList.add("error");
          return;
        }
        textarea.value = next.join("\n");
        const sourceKey = item => `${item.source || "panelapp"}:${item.id}`;
        const currentSources = workspace.panelAppDraftSources ?? workspace.panelAppSources ?? [];
        const priorSource = currentSources.find(item => sourceKey(item) === `${panel.source}:${detail.id}`);
        const currentGenes = new Set(current);
        const introducedGenes = mode.value === "replace"
          ? imported
          : [...(priorSource?.imported_genes || []), ...imported.filter(gene => !currentGenes.has(gene))];
        const source = {
          source: panel.source, id: detail.id, name: detail.name, version: detail.version,
          evidence: isAcmg ? `ACMG SF v${detail.version}` : (evidence.value === "green_amber" ? "Green + Amber" : "Green"),
          mode: mode.value, gene_count: imported.length, fetched_at: detail.fetched_at,
          source_url: detail.source_url, imported_genes: [...new Set(introducedGenes)],
        };
        workspace.panelAppDraftGenes = next;
        const existing = mode.value === "replace" ? [] : currentSources;
        workspace.panelAppDraftSources = [...existing.filter(item =>
          `${item.source || "panelapp"}:${item.id}` !== `${source.source}:${source.id}`), source];
        this.renderPanelAppSources(
          sourceHost, workspace.panelAppDraftSources,
          item => this.removePanelSource(workspace, textarea, sourceHost, item),
        );
        closeDialog();
      });
      controls.append(modeLabel, importButton);
      const notes = node("p", undefined, "panelapp-note");
      notes.textContent = isAcmg
        ? `Built-in ${detail.current ? "current" : "historical"} ACMG Secondary Findings snapshot (PMID ${detail.publication_pmid}).`
        : (Number(String(detail.version).split(".")[0]) < 1
          ? "This is a pre-version 1 panel; evidence ratings may not be final."
          : "Only gene entities are imported. STRs and genomic regions are excluded.");
      card.append(title, counts, controls, notes);
      preview.append(card);
    } catch (error) {
      status.textContent = error.message;
      status.classList.add("error");
    }
  }

  applyFilters(workspace, form) {
    const values = new FormData(form);
    const genes = String(values.get("genes") || "").split(/[,;\s]+/).map(item => item.trim()).filter(Boolean);
    const filterMode = String(values.get("filterMode") || "all");
    const filterStatuses = values.getAll("filterStatus").map(String);
    if (["selected", "exclude"].includes(filterMode) && !filterStatuses.length) {
      workspace.error = "Select at least one FILTER flag, or choose another VCF FILTER mode.";
      this.renderWorkspace();
      return;
    }
    const minPriority = String(values.get("minPriority") || "");
    const maxPriority = String(values.get("maxPriority") || "");
    if (minPriority !== "" && maxPriority !== "" && Number(minPriority) > Number(maxPriority)) {
      workspace.error = "Minimum priority cannot exceed maximum priority.";
      this.renderWorkspace();
      return;
    }
    workspace.filters = {
      genes: Array.from(new Set(genes)).slice(0, 5000), maxAf: String(values.get("maxAf") || ""),
      populationFrequency: String(values.get("populationFrequency") || "MAX_AF"),
      includeMissingAf: values.has("includeMissingAf"),
      consequences: values.getAll("consequence").map(String),
      clinicalSignificances: values.getAll("clinicalSignificance").map(String),
      inheritanceCandidates: values.getAll("inheritanceCandidate").map(String),
      familyEvidence: values.getAll("familyEvidence").map(String),
      familyPattern: values.getAll("familyPattern").map(String),
      priorityClasses: values.getAll("priorityClass").map(String),
      minPriority, maxPriority,
      filterMode, filterStatuses,
      minDepth: String(values.get("minDepth") || ""),
      minVaf: String(values.get("minVaf") || ""), minQuality: String(values.get("minQuality") || ""),
    };
    workspace.panelAppSources = genes.length
      ? [...(workspace.panelAppDraftSources ?? workspace.panelAppSources ?? [])] : [];
    workspace.panelAppDraftSources = null;
    workspace.panelAppDraftGenes = null;
    this.restartFilteredWorkspace(workspace);
  }

  resetFilters(workspace) {
    workspace.filters = this.emptyFilters();
    workspace.panelAppSources = [];
    workspace.panelAppDraftSources = null;
    workspace.panelAppDraftGenes = null;
    this.restartFilteredWorkspace(workspace);
  }

  restartFilteredWorkspace(workspace) {
    workspace.error = "";
    if (workspace.sample.paged_variants) {
      workspace.items = [];
      workspace.cursor = null;
      workspace.previousCursor = null;
      workspace.pageOffset = 0;
      return this.loadPreparedPage(workspace);
    }
    this.updateFilteredVariants(workspace);
    if (!workspace.initialized && !workspace.loading) return this.loadPage(workspace);
  }

  updateFilteredVariants(workspace) {
    if (!workspace.allItems) return;
    const filters = {...this.emptyFilters(), ...workspace.filters};
    const genes = new Set((workspace.gene ? [workspace.gene] : filters.genes).map(gene => gene.toUpperCase()));
    const intersects = (requested, values) => !requested.length || requested.some(value => values.includes(value));
    const aliases = {LOW_DP: "LOW_DEPTH", LOW_AD: "LOW_ALTERNATE_DEPTH", LOWQUAL: "LOW_QUAL"};
    workspace.items = workspace.allItems.filter(item => {
      const data = item.filter_data || {};
      const annotations = data.annotations?.length ? data.annotations : [{
        gene: item.gene, consequence: item.consequence,
        population_frequencies: {MAX_AF: item.population_af},
      }];
      const annotation = annotations.find(row => (!genes.size || genes.has((row.gene || "").toUpperCase()))
        && intersects(filters.consequences.map(value => value.toLowerCase()),
          (row.consequence || "").toLowerCase().split("&")));
      if (!annotation) return false;
      if (filters.maxAf !== "") {
        const raw = filters.populationFrequency === "MAX_AF"
          ? item.population_af : annotation.population_frequencies?.[filters.populationFrequency];
        const af = this.variantFilterNumber(raw, 1);
        if (af === null ? !filters.includeMissingAf : af > Number(filters.maxAf)) return false;
      }
      if (filters.clinicalSignificances.length) {
        const classes = data.clinical_significances || [];
        if (!filters.clinicalSignificances.some(value => value === "__not_reported__"
          ? !classes.length : classes.includes(value.toLowerCase().replaceAll("_", " ")))) return false;
      }
      const zygosities = (item.zygosities || []).map(value => value.toLowerCase());
      const chromosome = String(item.chromosome).toUpperCase().replace(/^CHR/, "");
      const inheritance = {
        compound: annotation.compound, dominant: zygosities.includes("het"),
        recessive: zygosities.includes("hom_alt"), x_linked: chromosome === "X",
        y_linked: chromosome === "Y", mitochondrial: ["M", "MT"].includes(chromosome),
      };
      if (filters.inheritanceCandidates.length && !filters.inheritanceCandidates.some(value => inheritance[value])) return false;
      const family = [...(data.family_evidence || []), ...(annotation.parental_compound ? ["parental_compound"] : [])];
      if (!intersects(filters.familyEvidence, family)) return false;
      if (filters.familyPattern.some(pattern => {
        const [member, state] = pattern.split(":");
        return (data.family_carriers || []).includes(Number(member)) !== (state === "present");
      })) return false;
      const priority = item.priority || {};
      if (!intersects(filters.priorityClasses, [priority.band])) return false;
      const priorityScore = this.variantFilterNumber(priority.normalized_score, 100);
      if (filters.minPriority !== "" && (priorityScore === null || priorityScore < Number(filters.minPriority))) return false;
      if (filters.maxPriority !== "" && (priorityScore === null || priorityScore > Number(filters.maxPriority))) return false;
      const statuses = (item.filter_status || []).flatMap(value => value.toUpperCase().split(/[;,]/))
        .map(value => value.trim()).map(value => aliases[value] || value);
      if (filters.filterMode === "pass" && statuses.some(value => !["", ".", "PASS"].includes(value))) return false;
      const selectedStatus = filters.filterStatuses.some(value => statuses.includes(aliases[value.toUpperCase()] || value.toUpperCase()));
      if (filters.filterMode === "selected" && !selectedStatus) return false;
      if (filters.filterMode === "exclude" && selectedStatus) return false;
      for (const [filter, field] of [["minDepth", "depth"], ["minVaf", "allele_fraction"], ["minQuality", "quality"]]) {
        const number = this.variantFilterNumber(item[field], field === "allele_fraction" ? 1 : null);
        if (filters[filter] !== "" && (number === null || number < Number(filters[filter]))) return false;
      }
      return true;
    });
    this.sortVariantItems(workspace);
    workspace.scrollTop = 0;
    workspace.pinnedVariantId = null;
    if (workspace.detail && !workspace.items.some(item => String(item.variant_id) === String(workspace.detail.variant_id))) {
      workspace.detailController?.abort();
      workspace.detail = null;
      workspace.priorityExplanation = null;
    }
    if (workspace.priorityExplanation && !workspace.items.some(item => item.variant_id === workspace.priorityExplanation.variant_id)) {
      workspace.priorityExplanation = null;
    }
    if (!workspace.loading && workspace.key === this.activeWorkspace) this.renderWorkspace();
  }

  variantFilterNumber(raw, maximum = null) {
    if (typeof raw !== "number" && typeof raw !== "string") return null;
    if (typeof raw === "string" && !/^[+-]?(?:\d+\.?\d*|\.\d+)(?:e[+-]?\d+)?$/i.test(raw.trim())) return null;
    const number = Number(raw);
    return Number.isFinite(number) && number >= 0 && (maximum === null || number <= maximum) ? number : null;
  }

  loadColumnOrder() {
    const fallback = VARIANT_COLUMNS.map(column => column.key);
    try {
      const stored = JSON.parse(localStorage.getItem(COLUMN_STORAGE_KEY) || "[]");
      const saved = Array.isArray(stored) ? stored.filter(key => key !== "clinical_significance") : stored;
      if (Array.isArray(saved) && new Set(saved).size === saved.length
          && saved[0] === "filter_alert" && saved.every(key => VARIANT_COLUMNS_BY_KEY.has(key))) {
        for (const key of fallback.filter(key => !saved.includes(key))) {
          const following = fallback.slice(fallback.indexOf(key) + 1).find(next => saved.includes(next));
          saved.splice(following ? saved.indexOf(following) : saved.length, 0, key);
        }
        return saved;
      }
    } catch {
      // Storage can be unavailable in embedded hosts; the default remains usable.
    }
    return fallback;
  }

  loadColumnWidths() {
    const fallback = Object.fromEntries(VARIANT_COLUMNS.map(column => [column.key, column.width]));
    try {
      const saved = JSON.parse(localStorage.getItem(COLUMN_WIDTH_STORAGE_KEY) || "{}");
      if (saved && typeof saved === "object" && !Array.isArray(saved)) {
        VARIANT_COLUMNS.forEach(column => {
          const width = Number(saved[column.key]);
          if (Number.isFinite(width)) fallback[column.key] = Math.min(600, Math.max(48, width));
        });
      }
    } catch {
      // Storage can be unavailable in embedded hosts; the default remains usable.
    }
    return fallback;
  }

  columnTemplate() {
    return this.columnOrder.map(key => `${this.columnWidths[key]}px`).join(" ");
  }

  columnTableWidth() {
    return this.columnOrder.reduce((total, key) => total + this.columnWidths[key], 0);
  }

  applyColumnLayout() {
    const template = this.columnTemplate();
    const width = `${this.columnTableWidth()}px`;
    this.shadowRoot.querySelectorAll(".variant-grid").forEach(grid => {
      grid.style.gridTemplateColumns = template;
      grid.style.minWidth = width;
    });
    const body = this.shadowRoot.querySelector(".virtual-body");
    if (body) body.style.minWidth = width;
  }

  columnHeader(workspace, key) {
    const definition = VARIANT_COLUMNS_BY_KEY.get(key);
    const cell = node("span", undefined, "column-header");
    cell.setAttribute("role", "columnheader");
    if (key === "filter_alert") {
      cell.classList.add("filter-column-header");
      cell.setAttribute("aria-label", "Filter alert");
      return cell;
    }
    const sortDefinition = SORTABLE_VARIANT_COLUMNS.get(key);
    let label;
    if (sortDefinition) {
      cell.classList.add("sortable-column-header");
      const active = workspace.sort?.key === key;
      const direction = active ? workspace.sort.direction : "";
      label = node("button", undefined, `column-sort-button${active ? " active" : ""}`);
      label.type = "button";
      label.title = `Sort ${definition.label} ${sortDefinition.description}`;
      label.setAttribute("aria-label", active
        ? `${definition.label}, sorted ${direction === "desc" ? "descending" : "ascending"}. Activate to reverse order.`
        : `Sort ${definition.label} ${sortDefinition.description}.`);
      label.append(
        node("span", definition.label, "column-label"),
        node("span", active ? (direction === "desc" ? "▼" : "▲") : "↕", "column-sort-indicator"),
      );
      cell.setAttribute("aria-sort", active
        ? (direction === "desc" ? "descending" : "ascending") : "none");
      label.addEventListener("click", () => this.toggleVariantSort(workspace, key));
    } else {
      label = node("span", definition.label, "column-label");
    }
    const dragHandle = node("span", "⋮⋮", "column-drag-handle");
    const resizeHandle = node("span", "↔", "column-resize-handle");
    cell.dataset.column = key;
    dragHandle.draggable = true;
    dragHandle.title = `Drag to move ${definition.label}`;
    dragHandle.setAttribute("aria-label", `Drag to move ${definition.label}`);
    resizeHandle.title = `Resize ${definition.label}`;
    resizeHandle.setAttribute("aria-label", `Resize ${definition.label}`);
    dragHandle.addEventListener("dragstart", event => {
      this.draggedColumn = key;
      cell.classList.add("dragging");
      event.dataTransfer.effectAllowed = "move";
      event.dataTransfer.setData("text/plain", key);
    });
    dragHandle.addEventListener("dragend", () => {
      this.draggedColumn = null;
      cell.classList.remove("dragging");
      this.shadowRoot.querySelectorAll(".column-header").forEach(item => item.classList.remove("drop-target"));
    });
    cell.addEventListener("dragover", event => {
      if (!this.draggedColumn || this.draggedColumn === key) return;
      event.preventDefault();
      event.dataTransfer.dropEffect = "move";
      cell.classList.add("drop-target");
    });
    cell.addEventListener("dragleave", () => cell.classList.remove("drop-target"));
    cell.addEventListener("drop", event => {
      event.preventDefault();
      cell.classList.remove("drop-target");
      const source = this.draggedColumn || event.dataTransfer.getData("text/plain");
      if (!VARIANT_COLUMNS_BY_KEY.has(source) || source === key) return;
      const next = this.columnOrder.filter(item => item !== source);
      let targetIndex = next.indexOf(key);
      const bounds = cell.getBoundingClientRect();
      if (event.clientX > bounds.left + bounds.width / 2) targetIndex += 1;
      next.splice(targetIndex, 0, source);
      this.columnOrder = next;
      try { localStorage.setItem(COLUMN_STORAGE_KEY, JSON.stringify(next)); } catch {}
      this.renderWorkspace();
    });
    resizeHandle.addEventListener("pointerdown", event => {
      event.preventDefault();
      event.stopPropagation();
      const startX = event.clientX;
      const startWidth = this.columnWidths[key];
      const resize = moveEvent => {
        this.columnWidths[key] = Math.min(600, Math.max(48, startWidth + moveEvent.clientX - startX));
        this.applyColumnLayout();
      };
      const stopResize = () => {
        window.removeEventListener("pointermove", resize);
        window.removeEventListener("pointerup", stopResize);
        try { localStorage.setItem(COLUMN_WIDTH_STORAGE_KEY, JSON.stringify(this.columnWidths)); } catch {}
      };
      window.addEventListener("pointermove", resize);
      window.addEventListener("pointerup", stopResize);
    });
    cell.append(label, dragHandle, resizeHandle);
    return cell;
  }

  toggleVariantSort(workspace, key) {
    const definition = SORTABLE_VARIANT_COLUMNS.get(key);
    if (!definition) return;
    const active = workspace.sort?.key === key;
    workspace.sort = {
      key,
      direction: active
        ? (workspace.sort.direction === "asc" ? "desc" : "asc")
        : definition.firstDirection,
    };
    if (workspace.sample.paged_variants) return this.restartFilteredWorkspace(workspace);
    this.sortVariantItems(workspace);
    workspace.scrollTop = 0;
    if (workspace.key === this.activeWorkspace) this.renderWorkspace();
  }

  sortVariantItems(workspace) {
    const {key = "priority", direction = "desc"} = workspace.sort || {};
    const sign = direction === "desc" ? -1 : 1;
    const compare = (left, right) => left < right ? -1 : left > right ? 1 : 0;
    const annotationOrder = key === "gene" || key === "consequence";
    const genes = selectedAnnotationGenes(workspace);
    const sortValues = annotationOrder ? new Map(workspace.items.map(item => [
      item, (displayedAnnotation(item, genes) || item)[key],
    ])) : null;
    // Sort only the complete rows already calculated by the server. Keep the
    // row/priority objects intact so the selected detail and explanations agree.
    workspace.items = workspace.items.slice().sort((left, right) => {
      let order = 0;
      if (key === "priority") {
        order = compare(left.priority?.normalized_score ?? 0, right.priority?.normalized_score ?? 0)
          || compare(left.priority?.score ?? 0, right.priority?.score ?? 0);
      } else if (key === "population_af") {
        order = compare(left.population_af ?? -1, right.population_af ?? -1);
      } else if (annotationOrder) {
        let a = sortValues.get(left) || "";
        let b = sortValues.get(right) || "";
        // Empty text stays last in either direction, matching the table query.
        const missing = Number(!a.trim()) - Number(!b.trim());
        if (missing) return missing;
        if (key === "gene") {
          a = a.replace(/[A-Z]/g, char => char.toLowerCase());
          b = b.replace(/[A-Z]/g, char => char.toLowerCase());
        }
        order = compare(a, b);
      }
      return sign * order || compare(Number(left.variant_id), Number(right.variant_id));
    });
  }

  compactHgvs(raw, marker) {
    if (raw === null || raw === undefined || raw === "") return raw;
    return String(raw).split(/([&,])/).map(part => {
      const markerIndex = part.indexOf(marker);
      const compact = markerIndex >= 0 ? part.slice(markerIndex) : part;
      return compact.replace(/%3D/gi, "=");
    }).join("");
  }

  variantCell(item, key) {
    if (key === "clinvar_local") return this.clinvarTableStatus(item.clinvar_evidence || {});
    if (key === "genotypes") {
      return Array.isArray(item[key]) ? item[key].join(", ") : item[key];
    }
    if (key === "filter_alert" || key === "priority") return "";
    if (key === "hgvsc") return this.compactHgvs(item[key], "c.");
    if (key === "hgvsp") return this.compactHgvs(item[key], "p.");
    if (key === "allele_fraction") return formatVaf(item[key]);
    return item[key];
  }

  variantSectionButton(workspace, item, section, className) {
    const button = node("button", undefined, `table-detail-link ${className}`);
    button.type = "button";
    button.dataset.variantId = String(item.variant_id);
    button.addEventListener("click", event => {
      event.stopPropagation();
      this.loadDetail(workspace, item.variant_id, {section});
    });
    button.addEventListener("keydown", event => event.stopPropagation());
    return button;
  }

  updateCarrierCountCell(button, result) {
    const tooltip = button.nextElementSibling;
    const counts = result?.counts;
    button.firstElementChild.textContent = counts ? `${counts.same_run.total} (${counts.historical.total})` : "— (—)";
    button.setAttribute("aria-label", counts
      ? `Open variant carriers, ${counts.same_run.total} other samples in this run and ${counts.historical.total} in indexed history`
      : "Open variant carriers");
    tooltip.replaceChildren(node("strong", "Variant carriers"));
    if (!counts) {
      tooltip.append(node("span", result ? "Carrier counts unavailable." : "Loading carrier counts…"));
      return;
    }
    for (const [label, group] of [["Current run (other samples)", counts.same_run], ["Historical indexed runs", counts.historical]]) {
      const other = group.other ? `, ${group.other} other or unspecified` : "";
      tooltip.append(node("div", `${label}: ${group.heterozygous} heterozygous, ${group.homozygous} homozygous${other}`));
    }
    if (result.skipped) tooltip.append(node("div", "Some indexed runs could not be read."));
  }

  async loadVisibleCarrierCounts(workspace) {
    if (workspace.key !== this.activeWorkspace || workspace.carrierCountsController) return;
    const buttons = () => [...this.shadowRoot.querySelectorAll(".table-carrier-count")];
    const cache = workspace.carrierCounts ??= new Map();
    const variantIds = buttons().map(button => Number(button.dataset.variantId))
      .filter(id => !cache.has(id)).slice(0, PAGE_SIZE);
    if (!variantIds.length) return;

    const controller = new AbortController();
    workspace.carrierCountsController = controller;
    try {
      const payload = await this.request(
        `/runs/${encodeURIComponent(workspace.runId)}/samples/${workspace.sample.sample_id}/carrier-counts`,
        {
          method: "POST", headers: {"Content-Type": "application/json"},
          body: JSON.stringify({variant_ids: variantIds}), signal: controller.signal,
        },
      );
      if (controller.signal.aborted) return;
      for (const id of variantIds) cache.set(id, {counts: payload.counts?.[id], skipped: payload.skipped});
    } catch {
      if (controller.signal.aborted) return;
      for (const id of variantIds) cache.set(id, {});
    } finally {
      if (workspace.carrierCountsController === controller) workspace.carrierCountsController = null;
    }
    if (workspace.key !== this.activeWorkspace) return;
    for (const button of buttons()) {
      const result = cache.get(Number(button.dataset.variantId));
      if (result) this.updateCarrierCountCell(button, result);
    }
    this.loadVisibleCarrierCounts(workspace);
  }

  variantCellNode(workspace, item, key, annotation, genes = new Set()) {
    const cell = node("span");
    if (key === "population_af") {
      const button = this.variantSectionButton(
        workspace, item, "Population frequencies", "table-population-af",
      );
      button.append(node("span", value(item.population_af), "table-detail-badge"));
      button.title = "Open gnomAD population frequencies";
      button.setAttribute("aria-label", `AF_max ${button.textContent}. Open gnomAD population frequencies`);
      cell.append(button);
      return cell;
    }
    if (key === "carrier_counts") {
      const button = this.variantSectionButton(workspace, item, "Variant carriers", "table-carrier-count");
      button.append(node("span", undefined, "table-detail-badge"));
      const tooltip = node("span");
      tooltip.setAttribute("role", "tooltip");
      cell.append(button, tooltip);
      this.updateCarrierCountCell(button, workspace.carrierCounts?.get(Number(item.variant_id)));
      return cell;
    }
    if (key === "acmg_classification") {
      const button = this.variantSectionButton(workspace, item, "ACMG", "table-acmg-classification");
      button.setAttribute("aria-label", "Apri la classificazione ACMG della variante");
      button.append(...acmgBadges(item.acmg_classifications || []));
      if (!button.childElementCount) button.append(node("span", "—", "clinvar-classification other"));
      cell.append(button, this.tableClassificationTooltip(workspace, item));
      return cell;
    }
    if (key === "clinvar_local") {
      const evidence = item.clinvar_evidence || {};
      cell.textContent = this.clinvarTableStatus(evidence);
      cell.title = evidence.matching_status === "NOT_FOUND" ? "Not found in the local ClinVar snapshot"
        : this.clinvarClassificationLabels(evidence).join(" · ") || this.clinvarEvidenceStatus(evidence);
      return cell;
    }
    if (key === "filter_alert") {
      cell.classList.add("filter-alert-cell");
      if (workspace.detail?.variant_id === item.variant_id) {
        const marker = node("span", "●", "selected-variant-marker");
        marker.title = "Selected variant";
        marker.setAttribute("role", "img");
        marker.setAttribute("aria-label", "Selected variant");
        cell.append(marker);
      }
      const siteFilters = filterCodes(item.quality_flags?.site ?? item.filter_status);
      const genotypeFilters = filterCodes(item.quality_flags?.genotype);
      if (siteFilters.length || genotypeFilters.length) {
        const alert = node("span", "▲", "filter-alert");
        alert.setAttribute("role", "img");
        alert.setAttribute("aria-label", "Filtered variant");
        cell.append(filterTooltip(alert, "Filtered variant", [["Site", siteFilters], ["Genotype", genotypeFilters]]));
      }
      return cell;
    }
    if (key === "priority") {
      cell.classList.add("priority-cell");
      const priority = item.priority;
      if (!priority) {
        cell.append(document.createTextNode("—"));
        return cell;
      }
      const badge = node(
        "button", `${priority.band} · ${priority.normalized_score}`,
        `priority-badge priority-${String(priority.band).toLowerCase()}`,
      );
      badge.type = "button";
      badge.title = `Explain priority score (${priority.formula})`;
      badge.setAttribute("aria-label", `Explain priority ${priority.band}, score ${priority.normalized_score}`);
      badge.addEventListener("click", event => {
        event.stopPropagation();
        workspace.priorityExplanation = workspace.priorityExplanation?.variant_id === item.variant_id
          ? null : item;
        this.renderWorkspace();
      });
      cell.append(badge);
      return cell;
    }
    if (key === "gene" && (annotation?.gene || item.gene)) {
      const gene = (annotation || item).gene;
      cell.classList.add("gene-cell", "annotation-cell");
      const label = node("span", gene, "annotation-cell-label");
      label.title = `Right-click to open all ${gene} variants for this sample`;
      cell.append(label);
      cell.addEventListener("contextmenu", event => {
        event.preventDefault();
        event.stopPropagation();
        this.openGeneWorkspace(workspace, gene);
      });
      const related = item.display_annotations || [];
      if (related.length > 1) {
        const heading = related.every(row => row.overlaps) ? "Geni sovrapposti" : "Geni annotati";
        cell.append(annotationHint("ⓘ", heading, related.map(row => {
          const proximity = row.overlaps === false ? " · gene vicino" : "";
          const outside = genes.size && !genes.has(row.gene.toUpperCase()) ? " · fuori pannello" : "";
          const description = annotationDescription(row);
          return `${row.gene}${description ? ` · ${description}` : ""}${proximity}${outside}`;
        })));
      }
      return cell;
    }
    if (annotation && key === "consequence") {
      cell.classList.add("annotation-cell", "annotation-effect-cell");
      const label = node("span", value(annotation.consequence), "annotation-cell-label");
      label.title = annotationDescription(annotation);
      cell.append(label);
      if (annotation.more_severe_transcript) {
        cell.append(annotationHint("▲", "Conseguenza più severa su un altro trascritto", [
          `${annotation.gene} · ${annotationDescription(annotation.more_severe_transcript)}`,
        ]));
      }
      return cell;
    }
    if (annotation && ["hgvsc", "hgvsp", "exon_intron", "transcript"].includes(key)) {
      cell.textContent = value(this.variantCell(annotation, key));
      if (key === "transcript") cell.title = annotationDescription(annotation);
      return cell;
    }
    cell.append(document.createTextNode(value(this.variantCell(item, key))));
    return cell;
  }

  detailResizeHandle(host) {
    const handle = node("div", undefined, "detail-resize-handle");
    handle.tabIndex = 0;
    handle.title = "Drag to resize Variant info · Double-click to reset";
    handle.setAttribute("role", "separator");
    handle.setAttribute("aria-label", "Resize Variant info");
    handle.setAttribute("aria-orientation", "vertical");
    handle.setAttribute("aria-controls", "variant-detail-panel");
    handle.setAttribute("aria-valuemin", "20");
    handle.setAttribute("aria-valuemax", "80");
    handle.setAttribute("aria-valuenow", String(Math.round(this.detailPanelWidth)));
    const setWidth = width => {
      this.detailPanelWidth = Math.max(20, Math.min(80, width));
      host.style.setProperty("--detail-panel-width", `${this.detailPanelWidth}%`);
      handle.setAttribute("aria-valuenow", String(Math.round(this.detailPanelWidth)));
    };
    let drag = null;
    handle.addEventListener("pointerdown", event => {
      if (event.button !== 0 || drag) return;
      event.preventDefault();
      const panel = host.querySelector(".detail-panel");
      drag = {pointerId: event.pointerId, startX: event.clientX, startWidth: panel.getBoundingClientRect().width};
      handle.setPointerCapture(event.pointerId);
      host.classList.add("resizing-detail");
    });
    handle.addEventListener("pointermove", event => {
      if (!drag || event.pointerId !== drag.pointerId) return;
      setWidth((drag.startWidth + drag.startX - event.clientX) / host.clientWidth * 100);
    });
    const stopResize = event => {
      if (!drag || event.pointerId !== drag.pointerId) return;
      drag = null;
      host.classList.remove("resizing-detail");
      if (handle.hasPointerCapture(event.pointerId)) handle.releasePointerCapture(event.pointerId);
    };
    handle.addEventListener("pointerup", stopResize);
    handle.addEventListener("pointercancel", stopResize);
    handle.addEventListener("lostpointercapture", stopResize);
    handle.addEventListener("dblclick", () => setWidth(46));
    handle.addEventListener("keydown", event => {
      const widths = {ArrowLeft: this.detailPanelWidth + 2, ArrowRight: this.detailPanelWidth - 2, Home: 20, End: 80};
      if (!(event.key in widths)) return;
      event.preventDefault();
      setWidth(widths[event.key]);
    });
    return handle;
  }

  renderWorkspace() {
    this.viewportObserver?.disconnect();
    const host = this.shadowRoot.querySelector("#workspace");
    const workspace = this.workspaces.get(this.activeWorkspace);
    if (!workspace) {
      host.className = "workspace-empty";
      host.textContent = "Select an indexed run and open a sample.";
      return;
    }
    if (workspace.kind === "igv") {
      host.className = "igv-workspace";
      host.replaceChildren(this.renderIgvWorkspace(workspace));
      window.requestAnimationFrame(() => this.initializeIgvWorkspace(workspace));
      return;
    }
    if (workspace.kind === "clinical") {
      host.className = "clinical-workspace";
      host.replaceChildren(this.renderClinicalWorkspace(workspace));
      return;
    }
    const displayDetail = !workspace.loading && workspace.detail;
    host.className = `workspace-grid${displayDetail ? "" : " detail-closed"}`;
    const tablePanel = node("section", undefined, "table-panel");
    const heading = node("div", undefined, "sample-heading");
    const headingActions = node("div", undefined, "sample-heading-actions");
    const filterButton = node("button", undefined, `filter-toggle${this.activeFilterCount(workspace) ? " active" : ""}`);
    filterButton.type = "button";
    filterButton.setAttribute("aria-label", "Open variant filters");
    filterButton.setAttribute("aria-expanded", String(Boolean(workspace.filtersOpen)));
    filterButton.title = "Filter variants";
    filterButton.innerHTML = '<svg aria-hidden="true" viewBox="0 0 24 24"><path d="M3 5h18l-7 8v5l-4 2v-7z"/></svg>';
    const activeFilters = this.activeFilterCount(workspace);
    if (activeFilters) filterButton.append(node("span", String(activeFilters), "filter-count"));
    filterButton.addEventListener("click", () => {
      workspace.filtersOpen = !workspace.filtersOpen;
      this.renderWorkspace();
      if (workspace.filtersOpen) this.loadFilterOptions(workspace);
    });
    const pageLabel = workspace.sample.paged_variants && workspace.items.length
      ? `${workspace.pageOffset + 1}–${workspace.pageOffset + workspace.items.length} shown${workspace.gene || activeFilters ? " · filtered" : ""}`
      : null;
    headingActions.append(
      node("span", pageLabel || (workspace.gene
        ? `${workspace.items.length} gene variants loaded`
        : `${workspace.items.length} loaded${activeFilters ? " · filtered" : ` / ${workspace.sample.variant_count}`}`), "loaded-count"),
      filterButton,
    );
    heading.append(
      node("div", undefined, "sample-title"),
      headingActions,
    );
    heading.firstChild.append(
      node("h4", workspace.gene || workspace.sample.display_name),
      node("p", workspace.gene
        ? `${workspace.sample.display_name} · all variants annotated in ${workspace.gene}`
        : `${workspace.sample.role || "sample"} · ${workspace.sample.specimen_type || "specimen not specified"}`),
    );
    tablePanel.append(heading);
    if (workspace.filtersOpen) tablePanel.append(this.renderFilterPanel(workspace));
    if (workspace.error) tablePanel.append(node("p", workspace.error, "inline-error"));
    const viewport = node("div", undefined, "variant-viewport");
    const header = node("div", undefined, "variant-grid grid-header");
    const gridTemplate = this.columnTemplate();
    const tableWidth = this.columnTableWidth();
    header.style.gridTemplateColumns = gridTemplate;
    header.style.minWidth = `${tableWidth}px`;
    this.columnOrder.forEach(key => header.append(this.columnHeader(workspace, key)));
    const body = node("div", undefined, "virtual-body");
    body.style.minWidth = `${tableWidth}px`;
    body.style.height = `${workspace.items.length * ROW_HEIGHT}px`;
    const layer = node("div", undefined, "row-layer");
    body.append(layer);
    viewport.append(header, body);
    const genes = selectedAnnotationGenes(workspace);
    const renderVisible = () => {
      const offset = Math.max(0, viewport.scrollTop - header.offsetHeight);
      const start = Math.max(0, Math.floor(offset / ROW_HEIGHT) - OVERSCAN);
      const count = Math.ceil(viewport.clientHeight / ROW_HEIGHT) + OVERSCAN * 2;
      const end = Math.min(workspace.items.length, start + count);
      layer.style.transform = `translateY(${start * ROW_HEIGHT}px)`;
      layer.replaceChildren(...workspace.items.slice(start, end).map(item => this.variantRow(workspace, item, genes)));
      this.loadVisibleCarrierCounts(workspace);
      if (!workspace.sample.paged_variants && viewport.scrollTop + viewport.clientHeight >= viewport.scrollHeight - 240 && workspace.cursor && !workspace.loading) {
        this.loadPage(workspace);
      }
    };
    viewport.addEventListener("scroll", renderVisible, {passive: true});
    viewport.addEventListener("scroll", () => {
      workspace.scrollTop = viewport.scrollTop;
      workspace.scrollLeft = viewport.scrollLeft;
    }, {passive: true});
    tablePanel.append(viewport);
    const footer = node("div", undefined, "table-footer");
    if (workspace.loading) footer.append(node("span", workspace.loadingMessage || "Preparing Priority…", "loading"));
    else if (workspace.sample.paged_variants && (workspace.previousCursor || workspace.cursor)) {
      for (const [label, cursor] of [["Previous page", workspace.previousCursor], ["Next page", workspace.cursor]]) {
        const button = node("button", label);
        button.disabled = !cursor;
        button.addEventListener("click", () => this.loadPreparedPage(workspace, cursor));
        footer.append(button);
      }
      if (workspace.geneContextWarning) footer.append(node("span", workspace.geneContextWarning, "filter-message"));
      if (workspace.clinvarStatus === "ERROR") footer.append(node("span", "Local ClinVar data unavailable", "filter-message"));
    } else if (workspace.cursor) {
      const more = node("button", "Load next page");
      more.addEventListener("click", () => this.loadPage(workspace));
      footer.append(more);
    } else if (workspace.initialized) {
      if (workspace.geneContextWarning) footer.append(node("span", workspace.geneContextWarning, "filter-message"));
      if (workspace.clinvarStatus === "ERROR") footer.append(node("span", "Local ClinVar data unavailable", "filter-message"));
    }
    if (footer.childElementCount) tablePanel.append(footer);
    if (workspace.priorityExplanation && !workspace.loading) {
      tablePanel.append(this.priorityExplanationPanel(workspace));
    }
    if (displayDetail) {
      const previous = host.querySelector(".detail-panel");
      const next = this.renderDetail(workspace);
      const retained = previous?.dataset.variantId === next.dataset.variantId;
      const detailScroll = retained ? previous.querySelector(".detail-panel-scroll").scrollTop : 0;
      if (retained) this.preserveDetailState(previous, next);
      host.style.setProperty("--detail-panel-width", `${this.detailPanelWidth}%`);
      host.replaceChildren(tablePanel, this.detailResizeHandle(host), next);
      next.querySelector(".detail-panel-scroll").scrollTop = detailScroll;
    }
    else host.replaceChildren(tablePanel);
    if ("ResizeObserver" in window) {
      this.viewportObserver = new ResizeObserver(renderVisible);
      this.viewportObserver.observe(viewport);
    }
    window.requestAnimationFrame(() => {
      viewport.scrollTop = workspace.scrollTop;
      viewport.scrollLeft = workspace.scrollLeft;
      renderVisible();
    });
  }

  variantRow(workspace, item, genes = selectedAnnotationGenes(workspace)) {
    const selected = workspace.detail?.variant_id === item.variant_id;
    const row = node("div", undefined, `variant-grid variant-row${selected ? " selected" : ""}`);
    row.setAttribute("role", "button");
    if (selected) row.setAttribute("aria-current", "true");
    row.tabIndex = 0;
    row.style.gridTemplateColumns = this.columnTemplate();
    row.style.minWidth = `${this.columnTableWidth()}px`;
    const annotation = displayedAnnotation(item, genes);
    this.columnOrder.forEach(key => row.append(this.variantCellNode(workspace, item, key, annotation, genes)));
    row.addEventListener("click", () => this.loadDetail(workspace, item.variant_id));
    row.addEventListener("keydown", event => {
      if (event.key === "Enter" || event.key === " ") {
        event.preventDefault();
        this.loadDetail(workspace, item.variant_id);
      }
    });
    return row;
  }

  priorityExplanationPanel(workspace) {
    const item = workspace.priorityExplanation;
    const priority = item?.priority;
    const panel = node("section", undefined, "priority-explanation-panel");
    panel.setAttribute("aria-label", "Priority score explanation");
    if (!priority) return panel;

    const header = node("header", undefined, "priority-explanation-heading");
    const identity = node("div");
    identity.append(
      node("h4", `Priority ${priority.band} · ${priority.normalized_score}/100`),
      node("p", this.priorityVariantIdentity(item)),
    );
    const close = node("button", "×", "priority-explanation-close");
    close.type = "button";
    close.setAttribute("aria-label", "Close priority explanation");
    close.addEventListener("click", () => {
      workspace.priorityExplanation = null;
      this.renderWorkspace();
    });
    header.append(identity, close);

    const summary = node("div", undefined, "priority-score-summary");
    summary.append(
      node("strong", priority.formula, "priority-formula"),
      node("span", `Normalized: ${priority.normalized_score}/100 · ruleset ${priority.ruleset}`),
    );
    const components = node("div", undefined, "priority-components");
    (priority.components || []).forEach(component => {
      const card = node("article", undefined, `priority-component${component.applicable ? "" : " not-applicable"}`);
      const title = node("div", undefined, "priority-component-title");
      title.append(
        node("strong", component.label),
        node("span", component.applicable
          ? `${component.score} / ${component.max_score}${component.key === "maf" && !component.evaluated ? " · N/A" : ""}`
          : "N/A"),
      );
      card.append(title, node("p", component.reason));
      if (component.evidence?.length) {
        card.append(node("small", component.evidence.join(" · ")));
      }
      components.append(card);
    });
    const footer = node("div", undefined, "priority-explanation-footer");
    const missing = priority.missing_evidence?.length
      ? `Missing evidence: ${priority.missing_evidence.join(", ")}` : "No applicable evidence is missing.";
    const call = priority.call_confidence || {};
    footer.append(
      node("span", missing),
      node("span", `Call confidence: ${value(call.status)}${call.warnings?.length ? ` · ${call.warnings.join("; ")}` : ""}`),
      node("small", "Experimental review priority; it is not an ACMG/AMP classification or a diagnosis."),
    );
    const body = node("div", undefined, "priority-explanation-scroll");
    body.append(summary, components, footer);
    panel.append(header, body);
    return panel;
  }

  priorityVariantIdentity(item = {}) {
    const chromosome = String(item.chromosome || "").replace(/^chr/i, "");
    const locus = `chr${chromosome}:${value(item.position)} ${value(item.reference)}>${value(item.alternate)}`;
    const gene = String(item.gene || "").trim();
    const hgvsc = String(this.compactHgvs(item.hgvsc, "c.") || "").trim();
    const hgvsp = String(this.compactHgvs(item.hgvsp, "p.") || "").trim();
    const coding = [gene, hgvsc].filter(Boolean).join(":");
    const transcript = [coding, hgvsp ? `(${hgvsp})` : ""].filter(Boolean).join(" ");
    return [transcript, locus].filter(Boolean).join(" · ");
  }

  openIgvWorkspace(sourceWorkspace, detail) {
    if (!detail || detail.loading || detail.error) return;
    const key = `${sourceWorkspace.runId}:${sourceWorkspace.sample.sample_id}:igv`;
    let workspace = this.workspaces.get(key);
    if (!workspace) {
      workspace = {
        kind: "igv", key, runId: sourceWorkspace.runId, sample: sourceWorkspace.sample,
        sourceWorkspaceKey: sourceWorkspace.key, variant: {...detail}, manifest: null,
        loading: false, error: "", igvBrowser: null, igvElement: null,
        igvTrackSelection: {}, igvTrackBusy: new Set(), igvLoadedTracks: new Map(),
      };
      this.workspaces.set(key, workspace);
    } else {
      workspace.sourceWorkspaceKey = sourceWorkspace.key;
      workspace.variant = {...detail};
      workspace.error = "";
    }
    this.activeWorkspace = key;
    this.renderTabs();
    this.renderWorkspace();
    this.setRoute(workspace.runId, workspace.sample.sample_id, {
      view: "igv", variantId: detail.variant_id,
    });
    if (workspace.igvBrowser) this.updateIgvLocus(workspace);
  }

  openClinicalWorkspace(sourceWorkspace, detail) {
    if (!detail || detail.loading || detail.error) return;
    const key = `${sourceWorkspace.runId}:${sourceWorkspace.sample.sample_id}:clinical`;
    let workspace = this.workspaces.get(key);
    if (!workspace) {
      workspace = {
        kind: "clinical", key, runId: sourceWorkspace.runId, sample: sourceWorkspace.sample,
        sourceWorkspaceKey: sourceWorkspace.key, variant: {...detail}, clinicalElement: null,
        clinicalFrame: null,
      };
      this.workspaces.set(key, workspace);
    } else {
      workspace.sourceWorkspaceKey = sourceWorkspace.key;
      workspace.variant = {...detail};
    }
    this.activeWorkspace = key;
    this.renderTabs();
    this.renderWorkspace();
    this.setRoute(workspace.runId, workspace.sample.sample_id, {
      view: "clinical", variantId: detail.variant_id,
    });
  }

  clinicalBrowserSrc(workspace) {
    const variant = workspace.variant || {};
    const position = Math.max(1, Number(variant.position || 1));
    const referenceLength = Math.max(1, String(variant.reference || "").length);
    const chromosome = String(variant.chromosome || "").replace(/^chr/i, "");
    const displayChromosome = `chr${chromosome === "MT" ? "M" : chromosome}`;
    const url = new URL(CLINICAL_BROWSER_URL);
    url.searchParams.set("build", variant.reference_build || "GRCh38");
    url.searchParams.set("chr", displayChromosome);
    url.searchParams.set("start", String(Math.max(1, position - 25000)));
    url.searchParams.set("end", String(position + 25000));
    url.searchParams.set("position", String(position));
    url.searchParams.set("length", String(referenceLength));
    url.searchParams.set("allele", `${value(variant.reference, "?")}>${value(variant.alternate, "?")}`);
    return url.href;
  }

  renderClinicalWorkspace(workspace) {
    if (workspace.clinicalElement) {
      this.updateClinicalWorkspace(workspace);
      return workspace.clinicalElement;
    }
    const panel = node("section", undefined, "clinical-panel");
    const header = node("div", undefined, "clinical-panel-header");
    const identity = node("div", undefined, "clinical-panel-identity");
    identity.append(
      node("span", "Clinical context", "clinical-eyebrow"),
      node("h4", "ClinVar regional variants"),
      node("p", "Preparing locus…", "clinical-locus-label"),
    );
    const actions = node("div", undefined, "clinical-panel-actions");
    const back = node("button", "Back to variants");
    back.addEventListener("click", () => {
      const source = this.workspaces.get(workspace.sourceWorkspaceKey)
        || Array.from(this.workspaces.values()).find(item => (
          !item.kind && item.runId === workspace.runId
          && item.sample.sample_id === workspace.sample.sample_id
        ));
      if (!source) return;
      this.activeWorkspace = source.key;
      this.renderTabs();
      this.renderWorkspace();
      this.setRoute(source.runId, source.sample.sample_id);
    });
    const center = node("button", "Center on variant", "primary");
    center.addEventListener("click", () => {
      workspace.clinicalFrame.src = this.clinicalBrowserSrc(workspace);
    });
    actions.append(back, center);
    header.append(identity, actions);

    const note = node(
      "p",
      "ClinVar classifications may be condition-specific; conflicting submissions remain distinct evidence.",
      "clinical-note",
    );
    const frame = document.createElement("iframe");
    frame.className = "clinical-browser-frame";
    frame.title = `ClinVar regional variants for ${workspace.sample.display_name}`;
    frame.referrerPolicy = "no-referrer";
    panel.append(header, note, frame);
    workspace.clinicalElement = panel;
    workspace.clinicalFrame = frame;
    workspace.clinicalIdentity = identity;
    this.updateClinicalWorkspace(workspace);
    return panel;
  }

  updateClinicalWorkspace(workspace) {
    if (!workspace.clinicalElement) return;
    const variant = workspace.variant || {};
    const chromosome = String(variant.chromosome || "").replace(/^chr/i, "");
    workspace.clinicalIdentity.querySelector("h4").textContent =
      `ClinVar · ${workspace.sample.display_name}`;
    workspace.clinicalIdentity.querySelector(".clinical-locus-label").textContent =
      `chr${chromosome}:${value(variant.position)} ${value(variant.reference)}>${value(variant.alternate)}`;
    const src = this.clinicalBrowserSrc(workspace);
    if (workspace.clinicalFrame.dataset.clinicalSrc !== src) {
      workspace.clinicalFrame.dataset.clinicalSrc = src;
      workspace.clinicalFrame.src = src;
    }
  }

  renderIgvWorkspace(workspace) {
    if (workspace.igvElement) {
      this.updateIgvHeading(workspace);
      return workspace.igvElement;
    }
    const panel = node("section", undefined, "igv-panel");
    const header = node("div", undefined, "igv-panel-header");
    const identity = node("div", undefined, "igv-panel-identity");
    identity.append(
      node("span", "Read evidence", "igv-eyebrow"),
      node("h4", "IGV"),
      node("p", "Preparing locus…", "igv-locus-label"),
    );
    const actions = node("div", undefined, "igv-panel-actions");
    const trackPicker = node("details", undefined, "igv-track-picker");
    const trackSummary = node("summary", "Tracks", "igv-track-summary");
    const trackMenu = node("div", undefined, "igv-track-menu");
    trackMenu.append(
      node("strong", "Visible tracks"),
      node("p", "Tracks become available after the run resources are resolved."),
    );
    trackPicker.append(trackSummary, trackMenu);
    const back = node("button", "Back to variants");
    back.addEventListener("click", () => {
      const source = this.workspaces.get(workspace.sourceWorkspaceKey)
        || Array.from(this.workspaces.values()).find(item => (
          item.kind !== "igv" && item.runId === workspace.runId
          && item.sample.sample_id === workspace.sample.sample_id
        ));
      if (!source) return;
      this.activeWorkspace = source.key;
      this.renderTabs();
      this.renderWorkspace();
      this.setRoute(source.runId, source.sample.sample_id);
    });
    const center = node("button", "Center on variant", "primary");
    center.addEventListener("click", () => this.updateIgvLocus(workspace));
    actions.append(back, trackPicker, center);
    header.append(identity, actions);
    const status = node("p", "Loading read evidence configuration…", "igv-status");
    status.setAttribute("aria-live", "polite");
    const evidence = node("div", undefined, "igv-evidence-summary");
    const viewer = node("div", undefined, "igv-viewer");
    panel.append(header, evidence, status, viewer);
    workspace.igvElement = panel;
    workspace.igvNodes = {
      identity, evidence, status, viewer, trackPicker, trackSummary, trackMenu,
    };
    this.updateIgvHeading(workspace);
    return panel;
  }

  async initializeIgvWorkspace(workspace) {
    if (workspace.kind !== "igv" || workspace.igvBrowser || workspace.loading) {
      if (workspace.igvBrowser) workspace.igvBrowser.visibilityChange?.();
      return;
    }
    workspace.loading = true;
    workspace.igvNodes.status.className = "igv-status";
    workspace.igvNodes.status.textContent = "Resolving indexed alignment and reference…";
    try {
      workspace.manifest = await this.request(
        `/runs/${encodeURIComponent(workspace.runId)}/samples/${workspace.sample.sample_id}/igv-manifest`,
      );
      if (!workspace.manifest.available) {
        throw new Error((workspace.manifest.warnings || []).join(" ") || "Read evidence is unavailable.");
      }
      this.initializeIgvTrackSelection(workspace);
      this.renderIgvTrackMenu(workspace);
      workspace.igvNodes.status.textContent = "Loading IGV…";
      this.igvLibrary ||= (await import(IGV_MODULE_URL)).default;
      const locus = this.igvLocus(workspace);
      const config = {
        locus,
        loadDefaultGenomes: false,
        showNavigation: true,
        showRuler: true,
        showCenterGuide: true,
        showCursorTrackGuide: true,
        showSVGButton: true,
        roi: [this.igvVariantRoi(workspace)],
        tracks: workspace.manifest.tracks
          .filter(track => workspace.igvTrackSelection[track.id])
          .map(track => this.igvTrackConfig(track, workspace)),
      };
      const reference = workspace.manifest.reference || {};
      if (reference.local) {
        config.reference = {
          id: reference.id, name: reference.name,
          fastaURL: reference.fasta_url, indexURL: reference.index_url,
        };
        if (reference.compressed_index_url) {
          config.reference.compressedIndexURL = reference.compressed_index_url;
        }
      } else {
        config.genome = reference.genome || "hg38";
        config.loadDefaultGenomes = true;
      }
      workspace.igvBrowser = await this.igvLibrary.createBrowser(workspace.igvNodes.viewer, config);
      workspace.manifest.tracks.forEach(track => {
        const loaded = workspace.igvBrowser.findTracks?.("id", track.id)?.[0];
        if (loaded) workspace.igvLoadedTracks.set(track.id, loaded);
      });
      this.installIgvOverlayManagement(workspace);
      workspace.igvNodes.status.textContent = this.igvStatus(workspace);
    } catch (error) {
      workspace.error = error.message;
      workspace.igvNodes.status.className = "igv-status error";
      workspace.igvNodes.status.textContent = error.message;
    } finally {
      workspace.loading = false;
      this.renderIgvTrackMenu(workspace);
    }
  }

  initializeIgvTrackSelection(workspace) {
    workspace.igvTrackSelection ||= {};
    (workspace.manifest?.tracks || []).forEach(track => {
      if (!(track.id in workspace.igvTrackSelection)) {
        workspace.igvTrackSelection[track.id] = Boolean(track.default_visible);
      }
    });
  }

  renderIgvTrackMenu(workspace) {
    if (!workspace.igvNodes?.trackMenu) return;
    const tracks = workspace.manifest?.tracks || [];
    const selected = tracks.filter(track => workspace.igvTrackSelection?.[track.id]).length;
    workspace.igvNodes.trackSummary.textContent = tracks.length
      ? `Tracks ${selected}/${tracks.length}` : "Tracks";
    const heading = node("div", undefined, "igv-track-menu-heading");
    heading.append(
      node("strong", "Visible tracks"),
      node("span", "Load only the evidence you need."),
    );
    const list = node("div", undefined, "igv-track-list");
    let category = "";
    tracks.forEach(track => {
      if (track.category !== category) {
        category = track.category;
        list.append(node("h5", category || "Other"));
      }
      const row = node("label", undefined, "igv-track-option");
      const input = document.createElement("input");
      input.type = "checkbox";
      input.checked = Boolean(workspace.igvTrackSelection?.[track.id]);
      input.disabled = !workspace.igvBrowser || workspace.igvTrackBusy?.has(track.id);
      input.addEventListener("change", () => this.toggleIgvTrack(workspace, track, input.checked));
      const copy = node("span", undefined, "igv-track-option-copy");
      const title = node("span", undefined, "igv-track-option-title");
      title.append(node("strong", track.name), node("small", track.stage));
      copy.append(title, node("span", track.description || track.source));
      if (track.source) copy.append(node("small", track.source, "igv-track-source"));
      row.append(input, copy);
      list.append(row);
    });
    if (!tracks.length) list.append(node("p", "No compatible tracks were found.", "igv-track-empty"));
    workspace.igvNodes.trackMenu.replaceChildren(heading, list);
  }

  async toggleIgvTrack(workspace, track, visible) {
    if (!workspace.igvBrowser || workspace.igvTrackBusy.has(track.id)) return;
    const previous = Boolean(workspace.igvTrackSelection[track.id]);
    workspace.igvTrackSelection[track.id] = visible;
    workspace.igvTrackBusy.add(track.id);
    this.renderIgvTrackMenu(workspace);
    workspace.igvNodes.status.className = "igv-status";
    workspace.igvNodes.status.textContent = `${visible ? "Loading" : "Removing"} ${track.name}…`;
    try {
      if (visible) {
        const loaded = await workspace.igvBrowser.loadTrack(this.igvTrackConfig(track, workspace));
        if (loaded) workspace.igvLoadedTracks.set(track.id, loaded);
      } else {
        const loaded = workspace.igvLoadedTracks.get(track.id)
          || workspace.igvBrowser.findTracks?.("id", track.id)?.[0];
        if (loaded) await workspace.igvBrowser.removeTrack(loaded);
        workspace.igvLoadedTracks.delete(track.id);
      }
      workspace.igvNodes.status.textContent = this.igvStatus(workspace);
    } catch (error) {
      workspace.igvTrackSelection[track.id] = previous;
      workspace.igvNodes.status.className = "igv-status error";
      workspace.igvNodes.status.textContent = `Could not update ${track.name}: ${error.message}`;
    } finally {
      workspace.igvTrackBusy.delete(track.id);
      this.renderIgvTrackMenu(workspace);
    }
  }

  async updateIgvLocus(workspace) {
    this.updateIgvHeading(workspace);
    if (!workspace.igvBrowser) {
      this.initializeIgvWorkspace(workspace);
      return;
    }
    try {
      await workspace.igvBrowser.search(this.igvLocus(workspace));
      workspace.igvBrowser.clearROIs();
      await workspace.igvBrowser.loadROI(this.igvVariantRoi(workspace));
      const alignmentTracks = workspace.igvBrowser.findTracks?.("type", "alignment") || [];
      alignmentTracks.forEach(track => track.sort?.({
        chr: this.igvChromosome(workspace), position: Number(workspace.variant.position),
        option: "BASE", direction: "ASC",
      }));
      workspace.igvNodes.status.textContent = this.igvStatus(workspace);
    } catch (error) {
      workspace.igvNodes.status.className = "igv-status error";
      workspace.igvNodes.status.textContent = error.message;
    }
  }

  updateIgvHeading(workspace) {
    if (!workspace.igvNodes) return;
    const chromosome = this.igvChromosome(workspace);
    const variant = workspace.variant || {};
    workspace.igvNodes.identity.querySelector("h4").textContent = `IGV · ${workspace.sample.display_name}`;
    workspace.igvNodes.identity.querySelector(".igv-locus-label").textContent =
      `${chromosome}:${value(variant.position)} ${value(variant.reference)}>${value(variant.alternate)}`;
    workspace.igvNodes.evidence.replaceChildren(this.igvEvidenceSummary(workspace));
  }

  igvEvidenceSummary(workspace) {
    const variant = workspace.variant || {};
    const call = (variant.calls || [])[0] || {};
    const fields = [
      ["Gene", variant.gene],
      ["Consequence", variant.consequence],
      ["Genotype", call.genotype || (variant.genotypes || []).join(", ")],
      ["Depth", call.depth],
      ["Alt reads", call.alternate_depth],
      ["VAF", call.allele_fraction === null || call.allele_fraction === undefined
        ? null : `${(Number(call.allele_fraction) * 100).toFixed(1)}%`],
      ["QUAL", call.quality ?? variant.quality],
    ];
    const summary = node("dl", undefined, "igv-evidence-grid");
    fields.forEach(([label, fieldValue]) => {
      summary.append(node("div", undefined, "igv-evidence-item"));
      summary.lastElementChild.append(node("dt", label), node("dd", value(fieldValue)));
    });
    return summary;
  }

  igvTrackConfig(track, workspace) {
    const common = {
      id: track.id, name: `${track.name} · ${track.stage}`,
      type: track.type, format: track.format, url: track.url,
    };
    if (track.index_url) common.indexURL = track.index_url;
    if (track.indexed === false) common.indexed = false;
    if (track.source_type === "custom") {
      return {
        id: track.id, name: `${track.name} · ${track.stage}`, type: "annotation",
        sourceType: "custom", source: {
          // IGV expands query windows using fractional coordinates; the API expects integers.
          url: ({chr, start, end}) => track.url
            .replace("$CHR", encodeURIComponent(chr))
            .replace("$START", Math.max(0, Math.floor(start)))
            .replace("$END", Math.ceil(end)),
          contentType: "application/json",
        },
        displayMode: "EXPANDED", color: "#6c5aa7", height: 75,
        // Leave room for outward rounding within the API's 100000-base limit.
        visibilityWindow: 99998,
      };
    }
    if (track.type === "alignment") {
      if (track.mode === "split-reads") {
        return {
          ...common, showCoverage: false, showAlignments: true, showSoftClips: true,
          viewAsPairs: true, groupBy: "chimeric", colorBy: "pairOrientation",
          filter: {
            duplicates: true, vendorFailed: true, secondary: false,
            supplementary: false, mq: 0,
          },
          height: 220, maxHeight: 500, visibilityWindow: 30000,
        };
      }
      return {
        ...common, showCoverage: true, showAlignments: true, height: 300, maxHeight: 650,
        sort: {
          chr: this.igvChromosome(workspace), position: Number(workspace.variant.position),
          option: "BASE", direction: "ASC",
        },
      };
    }
    if (track.type === "variant") {
      return {...common, displayMode: "EXPANDED", height: 90, visibilityWindow: 1000000};
    }
    if (track.id === "refseq-transcripts") {
      return {...common, displayMode: "EXPANDED", color: "#365f91", height: 105};
    }
    if (track.id === "giab-difficult") {
      return {...common, displayMode: "COLLAPSED", color: "#b36b28", height: 45};
    }
    return {...common, displayMode: "COLLAPSED", color: "#4b8b6b", height: 55};
  }

  igvChromosome(workspace) {
    const raw = String(workspace.variant?.chromosome || "").replace(/^chr/i, "");
    const prefix = workspace.manifest?.reference?.contig_prefix ?? "chr";
    if (prefix) return `chr${raw === "MT" ? "M" : raw}`;
    return raw === "M" ? "MT" : raw;
  }

  igvLocus(workspace) {
    const position = Number(workspace.variant?.position || 1);
    const alleleSize = Math.max(
      String(workspace.variant?.reference || "").length,
      String(workspace.variant?.alternate || "").length,
    );
    const flank = alleleSize > 1 ? 200 : 100;
    return `${this.igvChromosome(workspace)}:${Math.max(1, position - flank)}-${position + flank}`;
  }

  igvVariantRoi(workspace) {
    const position = Number(workspace.variant?.position || 1);
    const length = Math.max(1, String(workspace.variant?.reference || "").length);
    return {
      name: "Selected variant", color: "rgba(255, 184, 0, 0.28)",
      features: [{chr: this.igvChromosome(workspace), start: position - 1, end: position - 1 + length}],
    };
  }

  igvStatus(workspace) {
    const warnings = workspace.manifest?.warnings || [];
    const reference = workspace.manifest?.reference?.local ? "run reference" : "hosted reference";
    const tracks = (workspace.manifest?.tracks || [])
      .filter(track => workspace.igvTrackSelection?.[track.id]);
    const labels = tracks.map(track => track.type).filter((item, index, all) => all.indexOf(item) === index);
    return `${labels.join(" + ") || "no tracks"} · ${reference}`
      + `${warnings.length ? ` · ${warnings.join(" ")}` : ""}`;
  }

  installIgvOverlayManagement(workspace) {
    this.removeIgvOverlayManagement(workspace);
    const igvRoot = this.installIgvTheme(workspace);
    let scheduled = false;
    const schedule = () => {
      if (scheduled) return;
      scheduled = true;
      window.requestAnimationFrame(() => {
        scheduled = false;
        this.clampIgvOverlays(workspace);
      });
    };
    const observer = new MutationObserver(schedule);
    observer.observe(igvRoot, {childList: true, subtree: true});
    workspace.igvOverlayObserver = observer;
    workspace.igvOverlaySchedule = schedule;
    workspace.igvOverlayRoot = igvRoot;
    igvRoot.addEventListener("click", schedule, true);
    igvRoot.addEventListener("pointerup", schedule, true);
    workspace.igvThemeLink?.addEventListener("load", schedule, {once: true});
    window.addEventListener("resize", schedule);
    window.addEventListener("scroll", schedule, true);
    schedule();
  }

  installIgvTheme(workspace) {
    const root = workspace.igvNodes.viewer.shadowRoot || workspace.igvNodes.viewer;
    let link = root.querySelector('link[data-helper-igv-theme="true"]');
    if (!link) {
      link = document.createElement("link");
      link.rel = "stylesheet";
      link.href = IGV_THEME_URL;
      link.dataset.helperIgvTheme = "true";
      root.append(link);
    }
    workspace.igvThemeLink = link;
    return root;
  }

  clampIgvOverlays(workspace) {
    if (!workspace?.igvElement?.isConnected) return;
    const selector = [
      ".igv-ui-popover", ".igv-track-label-popover", ".igv-menu-popup",
      ".igv-roi-menu", ".igv-ui-dropdown", ".igv-roi-table",
    ].join(",");
    const margin = 12;
    const igvRoot = workspace.igvNodes.viewer.shadowRoot || workspace.igvNodes.viewer;
    igvRoot.querySelectorAll(selector).forEach(overlay => {
      if (overlay.offsetParent === null || getComputedStyle(overlay).position !== "absolute") return;
      this.decorateIgvOverlay(overlay);
      const rect = overlay.getBoundingClientRect();
      let horizontalShift = 0;
      let verticalShift = 0;
      if (rect.right > window.innerWidth - margin) {
        horizontalShift = window.innerWidth - margin - rect.right;
      }
      if (rect.left + horizontalShift < margin) {
        horizontalShift += margin - (rect.left + horizontalShift);
      }
      if (rect.bottom > window.innerHeight - margin) {
        verticalShift = window.innerHeight - margin - rect.bottom;
      }
      if (rect.top + verticalShift < margin) {
        verticalShift += margin - (rect.top + verticalShift);
      }
      const left = Number.parseFloat(overlay.style.left);
      const top = Number.parseFloat(overlay.style.top);
      if (horizontalShift && Number.isFinite(left)) overlay.style.left = `${left + horizontalShift}px`;
      if (verticalShift && Number.isFinite(top)) overlay.style.top = `${top + verticalShift}px`;
    });
  }

  decorateIgvOverlay(overlay) {
    if (!overlay.classList.contains("igv-ui-popover")) return;
    const title = overlay.querySelector(":scope > div:first-child > div:first-child");
    if (!title || title.textContent.trim()) return;
    const content = overlay.querySelector(":scope > div:last-child")?.textContent || "";
    title.textContent = content.includes("Read Name")
      ? "Read details" : content.includes("HGVS") ? "Variant details" : "Genomic details";
  }

  removeIgvOverlayManagement(workspace) {
    workspace?.igvOverlayObserver?.disconnect();
    if (!workspace?.igvOverlaySchedule) return;
    workspace.igvOverlayRoot?.removeEventListener("click", workspace.igvOverlaySchedule, true);
    workspace.igvOverlayRoot?.removeEventListener("pointerup", workspace.igvOverlaySchedule, true);
    window.removeEventListener("resize", workspace.igvOverlaySchedule);
    window.removeEventListener("scroll", workspace.igvOverlaySchedule, true);
    workspace.igvOverlayObserver = null;
    workspace.igvOverlaySchedule = null;
    workspace.igvOverlayRoot = null;
    workspace.igvThemeLink = null;
  }

  removeIgvBrowser(workspace) {
    this.removeIgvOverlayManagement(workspace);
    if (!workspace?.igvBrowser || !this.igvLibrary) return;
    this.igvLibrary.removeBrowser(workspace.igvBrowser);
    workspace.igvBrowser = null;
    workspace.igvLoadedTracks?.clear();
  }

  async loadDetail(workspace, variantId, {section = null, refresh = false} = {}) {
    if (!refresh && workspace.detail?.variant_id === variantId && !workspace.detail.loading && !workspace.detail.error) {
      if (section) this.focusDetailSection(workspace, section);
      return;
    }
    if (workspace.pinnedVariantId && workspace.pinnedVariantId !== variantId) {
      workspace.items = workspace.items.filter(item => item.variant_id !== workspace.pinnedVariantId);
      workspace.pinnedVariantId = null;
    }
    const openedItem = workspace.items?.find(item => String(item.variant_id) === String(variantId))
      || (workspace.detail?.variant_id === variantId ? workspace.detail.tableItem : null);
    workspace.detailController?.abort();
    workspace.liftoverController?.abort();
    workspace.gnomadFrequencyController?.abort();
    workspace.carrierController?.abort();
    workspace.genePhenotypeController?.abort();
    window.clearTimeout(workspace.genePhenotypeTimer);
    workspace.detailController = new AbortController();
    const controller = workspace.detailController;
    workspace.detailCache ||= new Map();
    const responseCache = workspace.detailCache.get(variantId) || {};
    workspace.detailCache.delete(variantId);
    workspace.detailCache.set(variantId, responseCache);
    while (workspace.detailCache.size > 8) workspace.detailCache.delete(workspace.detailCache.keys().next().value);
    workspace.priorityExplanation = null;
    workspace.detail = {variant_id: variantId, loading: true};
    this.renderWorkspace();
    let loadCarriers = false;
    try {
      const payload = await this.request(
        `/runs/${encodeURIComponent(workspace.runId)}/samples/${workspace.sample.sample_id}/variants/${variantId}?compact=true`,
        {signal: controller.signal, cache: "no-store", responseCache},
      );
      if (controller.signal.aborted || workspace.detailController !== controller) return;
      const detail = this.expandVariantDetail(payload);
      const priorityItem = workspace.items.find(
        item => String(item.variant_id) === String(variantId),
      );
      const revision = JSON.stringify([
        detail.clinvar_evidence?.snapshot_id,
        detail.clinvar_evidence?.matching_status === "ERROR" ? "ERROR" : "AVAILABLE",
      ]);
      if (workspace.clinvarRevision && workspace.clinvarRevision !== revision) {
        workspace.pageController?.abort();
        workspace.items = []; workspace.cursor = null; workspace.initialized = false;
        workspace.loading = false; workspace.priorityExplanation = null; workspace.scrollTop = 0;
        workspace.clinvarRevision = revision;
        this.loadPage(workspace);
      }
      if (priorityItem && detail.priority) {
        priorityItem.priority = detail.priority;
        if (workspace.priorityExplanation?.variant_id === variantId) {
          workspace.priorityExplanation = priorityItem;
        }
      }
      workspace.detail = {
        ...detail, variant_id: variantId, carriers: null, carriersLoading: true,
        tableItem: priorityItem || openedItem,
        openSection: section,
        genePhenotypes: [], genePhenotypesLoading: true,
        classifications: [], classificationsLoading: true,
        liftover: null, liftoverLoading: true,
        gnomadFrequency: detail.gnomad_frequency || null,
        gnomadFrequencyLoading: !detail.gnomad_frequency,
      };
      loadCarriers = true;
    } catch (error) {
      if (controller.signal.aborted || workspace.detailController !== controller) return;
      if (error.name !== "AbortError") workspace.detail = {variant_id: variantId, error: error.message};
    }
    if (workspace.key === this.activeWorkspace) this.renderWorkspace();
    if (section) this.focusDetailSection(workspace, section);
    if (loadCarriers) {
      this.loadLiftover(workspace, variantId);
      if (!workspace.detail.gnomadFrequency || workspace.detail.gnomadFrequency.partial
          || workspace.detail.gnomadFrequency.non_ukb_pending
          || workspace.detail.gnomadFrequency.region_coverage_pending
          || workspace.detail.gnomadFrequency.availability !== "AVAILABLE") this.loadGnomadFrequency(workspace, variantId);
      this.loadCarriers(workspace, variantId);
      this.loadGenePhenotypes(workspace, variantId);
    }
  }

  async loadLiftover(workspace, variantId) {
    workspace.liftoverController = new AbortController();
    const controller = workspace.liftoverController;
    try {
      const projection = await this.request(
        `/runs/${encodeURIComponent(workspace.runId)}/samples/${workspace.sample.sample_id}/variants/${variantId}/liftover`,
        {signal: controller.signal},
      );
      if (controller.signal.aborted || workspace.liftoverController !== controller || workspace.detail?.variant_id !== variantId) return;
      workspace.detail.liftover = projection;
      workspace.detail.liftoverLoading = false;
    } catch (error) {
      if (error.name === "AbortError" || controller.signal.aborted || workspace.liftoverController !== controller || workspace.detail?.variant_id !== variantId) return;
      workspace.detail.liftoverError = error.message;
      workspace.detail.liftoverLoading = false;
    }
    this.renderDetailSection(workspace, "Variant details");
  }

  async loadGnomadFrequency(workspace, variantId) {
    workspace.gnomadFrequencyController = new AbortController();
    const controller = workspace.gnomadFrequencyController;
    try {
      const frequency = await this.request(
        `/runs/${encodeURIComponent(workspace.runId)}/samples/${workspace.sample.sample_id}`
          + `/variants/${variantId}/gnomad-frequency`,
        {signal: controller.signal},
      );
      if (controller.signal.aborted || workspace.gnomadFrequencyController !== controller || workspace.detail?.variant_id !== variantId) return;
      workspace.detail.gnomadFrequency = frequency;
      workspace.detail.gnomadFrequencyLoading = false;
      this.loadClassifications(workspace, variantId);
      if (frequency.cache === "miss" && frequency.priority_evidence_changed !== false && (frequency.retrieval_status === "NOT_FOUND"
          || ["observed", "not_observed_covered"].includes(frequency.status))) {
        this.refreshVariantPriorities(workspace);
      }
    } catch (error) {
      if (error.name === "AbortError" || controller.signal.aborted || workspace.gnomadFrequencyController !== controller || workspace.detail?.variant_id !== variantId) return;
      workspace.detail.gnomadFrequencyError = error.message;
      workspace.detail.gnomadFrequencyLoading = false;
    }
    this.renderDetailSection(workspace, "Population frequencies");
  }

  refreshVariantPriorities(workspace) {
    workspace.pageController?.abort();
    workspace.items = [];
    workspace.cursor = null;
    workspace.initialized = false;
    workspace.loading = false;
    workspace.error = "";
    this.loadPage(workspace);
  }

  async loadCarriers(workspace, variantId) {
    workspace.carrierController = new AbortController();
    const controller = workspace.carrierController;
    try {
      const carriers = await this.request(
        `/runs/${encodeURIComponent(workspace.runId)}/samples/${workspace.sample.sample_id}/variants/${variantId}/carriers`,
        {signal: controller.signal},
      );
      if (controller.signal.aborted || workspace.carrierController !== controller || workspace.detail?.variant_id !== variantId) return;
      workspace.detail.carriers = carriers;
      workspace.detail.carriersLoading = false;
    } catch (error) {
      if (error.name === "AbortError" || controller.signal.aborted || workspace.carrierController !== controller || workspace.detail?.variant_id !== variantId) return;
      workspace.detail.carriersError = error.message;
      workspace.detail.carriersLoading = false;
    }
    this.renderDetailSection(workspace, "Variant carriers");
  }

  async loadGenePhenotypes(workspace, variantId, attempt = 0) {
    if (attempt === 0) {
      workspace.genePhenotypeController?.abort();
      workspace.genePhenotypeController = new AbortController();
      this.loadClassifications(workspace, variantId);
    }
    const controller = workspace.genePhenotypeController;
    if (workspace.detail?.variant_id !== variantId) return;
    const genes = this.genePhenotypeGenes(workspace.detail.annotations || []);
    if (!genes.length) {
      workspace.detail.genePhenotypes = [];
      workspace.detail.genePhenotypesLoading = false;
      this.renderDetailSection(workspace, "Gene–phenotype");
      this.renderDetailSection(workspace, "ACMG");
      return;
    }
    try {
      const results = await Promise.all(genes.map(async gene => {
        const query = gene.hgnc ? `?hgnc_id=${encodeURIComponent(gene.hgnc)}` : "";
        try {
          return await this.request(
            `/knowledge/gene-phenotypes/${encodeURIComponent(gene.symbol)}${query}`,
            {signal: controller.signal},
          );
        } catch (error) {
          if (error.name === "AbortError") throw error;
          return {gene: gene.symbol, associations: [], error: error.message};
        }
      }));
      if (controller.signal.aborted || workspace.genePhenotypeController !== controller || workspace.detail?.variant_id !== variantId) return;
      const waitingForCache = results.some(result => (
        result.cache?.status !== "ready" || result.cache?.stale || result.cache?.refreshing
      ));
      const waitingForConstraint = results.some(result => result.gene_constraint?.refreshing);
      workspace.detail.genePhenotypes = results;
      workspace.detail.genePhenotypesLoading = waitingForCache;
      if (!waitingForCache && workspace.detail.automaticContextReady === false && !workspace.detail.classificationsLoading
          && !workspace.detail.automaticContextRetried) {
        workspace.detail.automaticContextRetried = true;
        this.loadClassifications(workspace, variantId, {refresh: true});
      }
      this.renderDetailSection(workspace, "Gene–phenotype");
      this.renderDetailSection(workspace, "ACMG");
      if ((waitingForCache || waitingForConstraint) && attempt < 12) {
        workspace.genePhenotypeTimer = window.setTimeout(
          () => this.loadGenePhenotypes(workspace, variantId, attempt + 1),
          1500,
        );
      }
    } catch (error) {
      if (error.name === "AbortError" || controller.signal.aborted || workspace.genePhenotypeController !== controller || workspace.detail?.variant_id !== variantId) return;
      workspace.detail.genePhenotypesError = error.message;
      workspace.detail.genePhenotypesLoading = false;
      this.renderDetailSection(workspace, "Gene–phenotype");
      this.renderDetailSection(workspace, "ACMG");
    }
  }

  async loadClassifications(workspace, variantId, {refresh = false} = {}) {
    const detail = workspace.detail;
    if (!detail || detail.variant_id !== variantId) return;
    const {gnomad_enrichment, ...metadata} = detail.metadata || {};
    const frequency = detail.gnomadFrequency || detail.gnomad_frequency;
    const signature = JSON.stringify([detail.acmg_revision, detail.annotations, metadata,
      frequency?.release, frequency?.availability, frequency?.variant_flags, frequency?.datasets]);
    workspace.classificationCache ||= new Map();
    let cached = workspace.classificationCache.get(variantId);
    if (refresh || cached?.signature !== signature || Date.now() - cached.createdAt > 25 * 60 * 1000) cached = null;
    try {
      if (!cached) {
        if (!workspace.classificationController || workspace.classificationController.signal.aborted) workspace.classificationController = new AbortController();
        cached = {signature, createdAt: Date.now()};
        cached.promise = (async () => {
          const response = await fetch("/api/acmg-calculator/classification/automatic", {
            method: "POST", headers: {"Content-Type": "application/json"},
            signal: workspace.classificationController.signal,
            body: JSON.stringify({run_id: workspace.runId, sample_id: workspace.sample.sample_id, variant_id: variantId}),
          });
          const payload = await response.json();
          if (!response.ok) throw Error(payload.detail || "Classificazioni non disponibili");
          return payload;
        })();
        workspace.classificationCache.delete(variantId);
        workspace.classificationCache.set(variantId, cached);
        while (workspace.classificationCache.size > 64) workspace.classificationCache.delete(workspace.classificationCache.keys().next().value);
      }
      detail.classificationsLoading = !cached.state;
      const payload = await cached.promise;
      if (workspace.classificationCache.get(variantId) !== cached) return;
      delete detail.classificationsError;
      const state = cached.state;
      detail.classifications = state?.classifications || payload.items || [];
      detail.automaticClassifications = state?.automaticClassifications || payload.automatic || [];
      detail.classificationMains = state?.classificationMains || payload.mains || [];
      detail.automaticContextReady = state?.automaticContextReady ?? payload.context_ready;
      detail.automaticContextRetried ||= state?.automaticContextRetried;
      if (payload.contexts) {
        const refreshed = new Set(payload.contexts.annotations.map(item => item.annotation_id));
        detail.interpretation_context = {...payload.contexts, annotations: [
          ...(detail.interpretation_context?.annotations || []).filter(item => !refreshed.has(item.annotation_id)),
          ...payload.contexts.annotations,
        ]};
      }
      cached.state = {classifications: detail.classifications, automaticClassifications: detail.automaticClassifications,
        classificationMains: detail.classificationMains, automaticContextReady: detail.automaticContextReady,
        automaticContextRetried: detail.automaticContextRetried};
    } catch (error) {
      if (workspace.classificationCache.get(variantId) === cached) workspace.classificationCache.delete(variantId);
      if (error.name === "AbortError") return;
      detail.classificationsError = error.message;
    }
    if (workspace.detail !== detail) return;
    detail.classificationsLoading = false;
    this.updateTableClassifications(workspace);
    this.renderDetailSection(workspace, "ACMG");
  }

  tableClassificationTooltip(workspace, item) {
    const tooltip = node("span");
    tooltip.setAttribute("role", "tooltip");
    const detail = String(workspace.detail?.variant_id) === String(item.variant_id) ? workspace.detail : null;
    const modes = {AUTOSOMAL_DOMINANT: "AD", AUTOSOMAL_RECESSIVE: "AR", X_LINKED: "XL",
      X_LINKED_DOMINANT: "XLD", X_LINKED_RECESSIVE: "XLR", Y_LINKED: "YL", MITOCHONDRIAL: "MT",
      SEMIDOMINANT: "SD", SEMI_DOMINANT: "SD", AUTOSOMAL_SEMIDOMINANT: "SD"};
    const groups = new Map();
    for (const record of item.acmg_classifications || []) {
      const identity = record.identity;
      const annotation = detail?.interpretation_context?.annotations?.find(annotation =>
        annotation.transcript === identity.transcript && annotation.contexts?.some(choice =>
          choice.context.gene?.identifier === identity.gene && choice.context.disease?.identifier === identity.disease));
      const context = annotation?.contexts.find(choice => choice.context.gene?.identifier === identity.gene
        && choice.context.disease?.identifier === identity.disease)?.context;
      const gene = record.gene_label || context?.gene?.label || annotation?.gene_symbol
        || identity.gene || item.gene || "Gene non disponibile";
      const key = JSON.stringify([identity.gene || gene, identity.transcript]);
      if (!groups.has(key)) groups.set(key, {gene, transcript: identity.transcript, rows: []});
      const association = detail?.genePhenotypes?.filter(result => String(result.gene).toUpperCase() === gene.toUpperCase())
        .flatMap(result => result.associations || []).find(association => association.disease_id === identity.disease);
      const disease = record.disease_label || context?.disease?.label || association?.disease;
      const phenotype = disease && disease !== identity.disease ? disease : "Fenotipo non disponibile";
      const inheritance = (identity.inheritance || []).map(mode => modes[mode] || mode).join("/") || "Ereditarietà non disponibile";
      const criteria = (record.applied_criteria || record.assessment?.criteria || []).map(criterion => {
        const standard = criterion.code === "PVS1" ? "VERY_STRONG" : criterion.code === "BA1" ? "STAND_ALONE"
          : /^(PS|BS)/.test(criterion.code) ? "STRONG" : criterion.code.startsWith("PM") ? "MODERATE" : "SUPPORTING";
        const suffix = {SUPPORTING: "supp", MODERATE: "mod", STRONG: "str", VERY_STRONG: "vstr"}[criterion.strength];
        return `${criterion.code}${suffix && criterion.strength !== standard ? `_${suffix}` : ""}`;
      }).join(", ");
      const label = ACMG_CLASSES[record.classification]?.[0] || "Non valutata";
      const tier = vusScoreTier(record.classification, record.points);
      const classification = tier ? `${label} ${tier} · ${record.points} ${record.points === 1 ? "punto" : "punti"}` : label;
      groups.get(key).rows.push(`${phenotype} (${inheritance}) · ${classification}${criteria ? ` (${criteria})` : ""}${record.requires_review || record.needs_review ? " · da ricontrollare" : ""}`);
    }
    for (const {gene, transcript, rows} of groups.values()) {
      tooltip.append(node("strong", `${gene} (${transcript || "Trascritto non disponibile"})`));
      const list = node("ul");
      for (const row of rows) list.append(node("li", row));
      tooltip.append(list);
    }
    if (!groups.size) {
      tooltip.append(node("strong", `${item.gene || "Gene non disponibile"} (${item.transcript || "Trascritto non disponibile"})`),
        node("span", "Non valutata · Apri ACMG"));
    }
    return tooltip;
  }

  updateTableClassifications(workspace) {
    const detail = workspace.detail;
    if (!detail || detail.loading || detail.classificationsError) return;
    const cached = workspace.classificationCache?.get(detail.variant_id);
    if (cached) cached.state = {classifications: detail.classifications, automaticClassifications: detail.automaticClassifications,
      classificationMains: detail.classificationMains, automaticContextReady: detail.automaticContextReady,
      automaticContextRetried: detail.automaticContextRetried};
    const records = this.classificationRecords(detail);
    for (const items of [workspace.items, workspace.allItems]) {
      const item = items?.find(item => String(item.variant_id) === String(detail.variant_id));
      if (item) item.acmg_classifications = records;
    }
    if (workspace.key !== this.activeWorkspace) return;
    const item = workspace.items?.find(item => String(item.variant_id) === String(detail.variant_id));
    if (!item) return;
    for (const button of this.shadowRoot.querySelectorAll(".table-acmg-classification")) {
      if (button.dataset.variantId !== String(item.variant_id)) continue;
      const focused = this.shadowRoot.activeElement === button;
      const cell = this.variantCellNode(workspace, item, "acmg_classification");
      button.parentElement.replaceWith(cell);
      if (focused) cell.querySelector("button").focus({preventScroll: true});
    }
  }

  focusDetailSection(workspace, title) {
    if (workspace.key !== this.activeWorkspace) return;
    const body = this.shadowRoot.querySelector(".detail-panel-content");
    const section = [...(body?.children || [])].find(item => item.dataset.disclosureKey === title);
    if (!section) return;
    section.open = true;
    const summary = section.querySelector("summary");
    summary?.focus({preventScroll: true});
    summary?.scrollIntoView({block: "nearest"});
    delete workspace.detail.openSection;
  }

  acmgAssociations(workspace) {
    const detail = workspace.detail;
    return this.genePhenotypeGenes(detail.annotations || []).flatMap(gene => {
      const result = (detail.genePhenotypes || []).find(item => String(item.gene).toUpperCase() === gene.symbol.toUpperCase());
      const associations = new Map((result?.associations || []).map(item => [item.disease_id || item.disease, item]));
      // The indexed context is already present when the knowledge cache is updating.
      for (const annotation of detail.interpretation_context?.annotations || []) {
        for (const choice of annotation.contexts || []) {
          const context = choice.context;
          const matches = gene.hgnc ? context.gene?.identifier === gene.hgnc
            : String(annotation.gene_symbol || "").toUpperCase() === gene.symbol.toUpperCase();
          if (matches && context.disease?.identifier && !associations.has(context.disease.identifier)) {
            associations.set(context.disease.identifier, {disease_id: context.disease.identifier,
              disease: context.disease.label || context.disease.identifier});
          }
        }
      }
      return [...associations.values()].map(association => ({gene, association}));
    });
  }

  acmgContent(workspace, associations) {
    const content = node("div", undefined, "detail-content acmg-content");
    if (workspace.detail.classificationMains?.length) content.append(node("p", "Automatico sul trascritto main: PVS1; BA1, BS1 e PM2 con profilo delle frequenze validato e dati valutabili. Criteri aggiuntivi nella scheda.", "detail-note"));
    if (!associations.length) {
      content.append(node("p", workspace.detail.genePhenotypesError || (workspace.detail.genePhenotypesLoading
        ? "Caricamento associazioni gene–fenotipo…" : "Nessuna associazione gene–fenotipo disponibile."), "empty"));
      return content;
    }
    for (const {gene, association} of associations) {
      const row = node("div", undefined, "acmg-association-row");
      const label = node("div", undefined, "acmg-association-label");
      label.append(node("strong", `${gene.symbol} · ${association.disease || association.disease_id}`));
      const inheritance = [...new Set(this.classificationContexts(workspace.detail, gene, association)
        .flatMap(item => item.choice.context.inheritance_modes || []))];
      const modes = {AUTOSOMAL_DOMINANT: "AD", AUTOSOMAL_RECESSIVE: "AR", X_LINKED: "X-linked", Y_LINKED: "Y-linked", MITOCHONDRIAL: "Mitocondriale"};
      const main = workspace.detail.classificationMains?.find(item => item.gene.toUpperCase() === gene.symbol.toUpperCase());
      label.append(node("small", [association.disease_id, ...inheritance.map(mode => modes[mode] || mode), main && `Main: ${main.transcript}`].filter(Boolean).join(" · ")));
      row.append(label, this.classificationButton(workspace, gene, association));
      content.append(row);
    }
    return content;
  }

  acmgClassificationSummary(workspace, associations) {
    const summary = node("span", undefined, "clinvar-classifications acmg-classifications");
    summary.setAttribute("aria-label", "Classificazioni ACMG HELPER");
    const detail = workspace.detail;
    if (detail.classificationsLoading || detail.classificationsError) {
      summary.append(node("span", detail.classificationsLoading ? "Caricamento…" : "Classificazioni non disponibili ⚠", "clinvar-classification other"));
      return summary;
    }
    const keys = new Set(associations.flatMap(({gene, association}) => this.classificationContexts(detail, gene, association)
      .map(item => JSON.stringify([item.choice.context.gene.identifier, association.disease_id]))));
    const assessed = new Set();
    const records = this.classificationRecords(detail).filter(record => {
      const key = JSON.stringify([record.identity.gene, record.identity.disease]);
      if (!keys.has(key)) return false;
      assessed.add(key);
      return true;
    });
    const unassessed = [...keys].filter(key => !assessed.has(key)).length;
    const missing = unassessed || Number(!records.length);
    for (let index = 0; index < missing; index++) records.push({classification: "NOT_EVALUATED"});
    for (const badge of acmgBadges(records, true)) {
      badge.title = "Classificazioni HELPER per associazione, trascritto ed ereditarietà; i risultati automatici usano il main";
      summary.append(badge);
    }
    return summary;
  }

  classificationContexts(detail, gene, association) {
    return (detail.interpretation_context?.annotations || []).flatMap(annotation => (
      annotation.contexts || []
    ).filter(choice => choice.context?.disease?.identifier === association.disease_id && (
      gene.hgnc ? choice.context?.gene?.identifier === gene.hgnc
        : String(annotation.gene_symbol || "").toUpperCase() === gene.symbol.toUpperCase()
    )).map(choice => ({annotation, choice})));
  }

  classificationRecords(detail) {
    const key = item => JSON.stringify([item.identity.gene, item.identity.disease, item.identity.transcript, item.identity.inheritance]);
    const records = new Map((detail.automaticClassifications || []).map(item => [key(item), {...item,
      classification: item.assessment.classification, points: item.assessment.total_points, requires_review: item.assessment.requires_review}]));
    // A saved worksheet wins only for its exact transcript, disease and inheritance.
    for (const item of detail.classifications || []) records.set(key(item), item);
    return [...records.values()];
  }

  classificationButton(workspace, gene, association) {
    const button = node("button", "Non valutata", "variant-classification-button");
    button.type = "button";
    button.dataset.disease = association.disease_id || "";
    button.setAttribute("aria-label", `Classificazione della variante per ${association.disease || association.disease_id}`);
    const contexts = this.classificationContexts(workspace.detail, gene, association);
    const genes = new Set(contexts.map(item => item.choice.context.gene.identifier));
    const saved = this.classificationRecords(workspace.detail).filter(item => (
      item.identity.disease === association.disease_id && genes.has(item.identity.gene)
    ));
    if (saved.length === 1) {
      const tier = vusScoreTier(saved[0].classification, saved[0].points);
      const label = tier ? `VUS ${tier}` : (ACMG_CLASSES[saved[0].classification]?.[0] || "Non valutata");
      button.textContent = `${label}${saved[0].requires_review || saved[0].needs_review ? " ⚠" : ""}`;
      button.dataset.classification = saved[0].classification;
      if (tier) button.dataset.vusTier = tier;
      button.dataset.origin = saved[0].automatic ? "AUTOMATIC" : "SAVED";
      button.title = `${saved[0].automatic ? "Automatico" : "Salvata"} · ${saved[0].identity.transcript} · ${saved[0].identity.inheritance.join(", ")} · ${saved[0].points} punti`;
      if (saved[0].automatic) button.title += ` · PVS1: ${saved[0].error || saved[0].pvs1?.reason || "Non determinato"}`;
      else button.title += ` · rev. ${saved[0].revision}${saved[0].needs_review ? " · da ricontrollare" : ""}`;
    } else if (saved.length > 1) {
      button.textContent = `${saved.length} classificazioni`;
      button.title = "Classificazioni distinte per trascritto ed ereditarietà";
    } else button.title = "Apri la scheda ACMG a punti per questa variante e questo fenotipo";
    if (workspace.detail.classificationsLoading) { button.textContent = "Caricamento…"; button.disabled = true; }
    if (workspace.detail.classificationsError) { button.textContent = "Classifica · ⚠"; button.title = workspace.detail.classificationsError; }
    if (!contexts.length) { button.disabled = true; button.title = "Contesto gene–malattia non disponibile nell'annotazione"; }
    button.addEventListener("click", async () => {
      button.disabled = true;
      try {
        const cached = workspace.classificationCache?.get(workspace.detail.variant_id);
        if (cached && Date.now() - cached.createdAt > 25 * 60 * 1000) await this.loadClassifications(workspace, workspace.detail.variant_id);
        const module = await import("./acmg-classification.js?v=20261201-acmg-vus-colors");
        module.openClassification(this, workspace, gene, association, saved);
      } catch (error) { button.title = error.message; button.textContent = "Classifica · ⚠"; }
      finally { button.disabled = false; }
    });
    return button;
  }

  preserveDetailState(previous, next) {
    const key = item => item.dataset.disclosureKey || item.querySelector("summary strong")?.textContent
      || item.querySelector("summary")?.textContent;
    const opened = new Map([previous, ...previous.querySelectorAll("details")]
      .filter(item => item.tagName === "DETAILS").map(item => [key(item), item.open]));
    for (const item of [next, ...next.querySelectorAll("details")]) {
      if (item.tagName === "DETAILS" && opened.has(key(item)) && !item.classList.contains("disabled")) {
        item.open = opened.get(key(item));
      }
    }
    for (const select of previous.querySelectorAll("select[aria-label]")) {
      const replacement = [...next.querySelectorAll("select[aria-label]")]
        .find(item => item.getAttribute("aria-label") === select.getAttribute("aria-label"));
      if (replacement && [...replacement.options].some(option => option.value === select.value)) {
        replacement.value = select.value;
        replacement.dispatchEvent(new Event("change"));
      }
    }
    next.scrollTop = previous.scrollTop;
  }

  renderDetailSection(workspace, title) {
    if (workspace.key !== this.activeWorkspace || workspace.loading || !workspace.detail || workspace.detail.loading) return;
    if (!this.shadowRoot) { this.renderWorkspace(); return; }
    const panel = this.shadowRoot.querySelector(".detail-panel");
    if (!panel || panel.dataset.variantId !== String(workspace.detail.variant_id)) return;
    const scroll = panel.querySelector(".detail-panel-scroll");
    const body = scroll.querySelector(".detail-panel-content");
    const previous = [...body.children].find(item => item.dataset.disclosureKey === title);
    if (!previous) return;
    const updated = this.renderDetail(workspace, title);
    const next = [...updated.querySelector(".detail-panel-content").children]
      .find(item => item.dataset.disclosureKey === title);
    if (!next) return;
    const scrollTop = scroll.scrollTop;
    this.preserveDetailState(previous, next);
    previous.replaceWith(next);
    if (title === "Variant details") panel.querySelector(".detail-identity")?.replaceWith(updated.querySelector(".detail-identity"));
    scroll.scrollTop = scrollTop;
  }

  renderDetail(workspace, section = null) {
    const panel = node("aside", undefined, "detail-panel");
    panel.id = "variant-detail-panel";
    panel.dataset.variantId = String(workspace.detail.variant_id);
    const header = node("header", undefined, "detail-panel-header");
    const scroll = node("div", undefined, "detail-panel-scroll");
    const clip = node("div", undefined, "detail-panel-clip");
    const body = node("div", undefined, "detail-panel-content");
    clip.append(body);
    scroll.append(clip);
    const heading = node("div", undefined, "detail-heading");
    const close = node("button", "×", "detail-close");
    close.type = "button";
    close.title = "Close variant detail";
    close.setAttribute("aria-label", "Close variant detail");
    close.addEventListener("click", () => {
      workspace.detailController?.abort();
      workspace.liftoverController?.abort();
      workspace.gnomadFrequencyController?.abort();
      workspace.carrierController?.abort();
      workspace.genePhenotypeController?.abort();
      window.clearTimeout(workspace.genePhenotypeTimer);
      workspace.detailController = null;
      workspace.liftoverController = null;
      workspace.gnomadFrequencyController = null;
      workspace.carrierController = null;
      workspace.genePhenotypeController = null;
      workspace.detail = null;
      this.renderWorkspace();
    });
    const headingActions = node("div", undefined, "detail-heading-actions");
    const calculator = node("button", "Valuta PVS1", "new-acmg-open");
    calculator.type = "button";
    calculator.disabled = Boolean(workspace.detail.loading || workspace.detail.error);
    calculator.addEventListener("click", async () => {
      const {openAcmgCalculator} = await import("./acmg-calculator.js?v=20261130-provisional-pvs1-1");
      openAcmgCalculator(this, workspace);
    });
    const inspect = node("button", "Inspect reads", "igv-open");
    inspect.type = "button";
    inspect.disabled = Boolean(workspace.detail.loading || workspace.detail.error);
    inspect.title = "Open this locus in a dedicated IGV tab";
    inspect.addEventListener("click", () => this.openIgvWorkspace(workspace, workspace.detail));
    const clinical = node("button", "Clinical region", "clinical-open");
    clinical.type = "button";
    clinical.disabled = Boolean(workspace.detail.loading || workspace.detail.error);
    clinical.title = "Show nearby ClinVar variants in JBrowse";
    clinical.addEventListener("click", () => this.openClinicalWorkspace(workspace, workspace.detail));
    headingActions.append(calculator, clinical, inspect);
    heading.append(node("h4", "Variant detail"), headingActions, close);
    header.append(heading);
    panel.append(header, scroll);
    if (workspace.detail.loading) {
      body.append(node("p", "Loading…", "loading"));
      return panel;
    }
    if (workspace.detail.error) {
      body.append(node("p", workspace.detail.error, "inline-error"));
      return panel;
    }
    const detail = workspace.detail;
    const calls = detail.calls || [];
    const annotations = detail.annotations || [];
    const identity = node("div", undefined, "detail-identity");
    const tableItem = workspace.items?.find(item => String(item.variant_id) === String(detail.variant_id))
      || detail.tableItem;
    const representative = tableItem && (displayedAnnotation(tableItem, selectedAnnotationGenes(workspace)) || tableItem);
    const annotationLabel = this.variantDetailAnnotationLabel(annotations, representative);
    identity.append(this.variantDetailIdentityRow({
      reference_build: detail.reference_build, chromosome: detail.chromosome,
      position: detail.position, reference: detail.reference, alternate: detail.alternate,
    }, annotationLabel, {original: true}));
    const projection = detail.liftover || {};
    if (projection.status === "mapped" || projection.status === "same_reference") {
      identity.append(this.variantDetailIdentityRow(
        projection.target || {}, annotationLabel, {projected: true},
      ));
    } else {
      const sourceBuild = String(detail.reference_build || "").toLowerCase();
      const targetBuild = projection.target_build
        || ((sourceBuild.includes("37") || sourceBuild === "hg19") ? "GRCh38" : "GRCh37");
      const state = detail.liftoverLoading
        ? "Resolving coordinates…"
        : this.assemblyProjectionStatus(projection.status, detail.liftoverError);
      identity.append(this.variantDetailIdentityRow(
        {reference_build: targetBuild}, "", {projected: true, status: state},
      ));
    }
    header.append(identity);
    const databaseIds = detail.database_ids || {};
    const clinvarSearchUrl = this.clinvarSearchUrl(databaseIds.dbsnp);

    if (!section || section === "Variant details") {
      const sampleEvidence = this.sampleEvidenceContent(calls, detail);
      const variantContent = node("div", undefined, "detail-content");
      const variantSummary = this.assemblyCoordinateSummary(detail);
      const identifierSummary = node("div", undefined, "detail-cards variant-identifier-grid");
      identifierSummary.append(this.detailCard([
        ["dbSNP", this.databaseIdentifierLinks("dbsnp", databaseIds.dbsnp)],
        [
          clinvarSearchUrl
            ? this.externalDatabaseLabel("ClinVar", clinvarSearchUrl, `Search ClinVar by ${databaseIds.dbsnp[0]}`)
            : "ClinVar",
          this.databaseIdentifierLinks("clinvar", databaseIds.clinvar),
        ],
        ["ClinGen Allele Registry", this.databaseIdentifierLinks("clingen", databaseIds.clingen)],
      ]));
      variantContent.append(
        node("h5", "Assembly coordinates"),
        variantSummary,
        this.assemblyProjectionNote(detail),
        node("h5", "Variant identifiers"),
        identifierSummary,
        node("h5", "Sample evidence"),
        sampleEvidence,
      );
      body.append(this.detailDisclosure("Variant details", variantContent, {
        open: true, status: `${calls.length} call${calls.length === 1 ? "" : "s"}`,
      }));
    }

    if (!section) {
      const clinvarEvidence = detail.clinvar_evidence || {};
      const clinvarContent = this.clinvarEvidenceContent(clinvarEvidence, databaseIds, clinvarSearchUrl);
      const clinvarSection = this.detailDisclosure(
        "ClinVar",
        clinvarContent,
        {
          disabled: clinvarEvidence.matching_status === "NOT_FOUND",
          open: Boolean(clinvarEvidence.has_conflict),
          status: this.clinvarEvidenceStatus(clinvarEvidence),
        },
      );
      clinvarSection.classList.add("clinvar-disclosure");
      clinvarSection.querySelector("summary strong").after(this.clinvarSourceInformation(clinvarEvidence));
      body.append(clinvarSection);

      const vcepEvidence = detail.clingen_vcep_evidence || {};
      const vcepSection = this.detailDisclosure(
        "ClinGen VCEP — Expert Panel Classifications",
        this.vcepEvidenceContent(vcepEvidence),
        {
          disabled: vcepEvidence.matching_status === "NOT_FOUND",
          status: this.vcepEvidenceStatus(vcepEvidence),
        },
      );
      vcepSection.classList.add("vcep-disclosure");
      vcepSection.querySelector("summary strong").after(this.vcepSourceInformation(vcepEvidence));
      body.append(vcepSection);
    }

    if (!section || section === "ACMG") {
      const associations = this.acmgAssociations(workspace);
      const acmgSection = this.detailDisclosure("ACMG", this.acmgContent(workspace, associations), {open: detail.openSection === "ACMG"});
      acmgSection.classList.add("acmg-disclosure");
      acmgSection.querySelector("summary").append(this.acmgClassificationSummary(workspace, associations));
      body.append(acmgSection);
    }

    if (!section || section === "Gene–phenotype") {
      const genePhenotypeGenes = this.genePhenotypeGenes(annotations);
      const associationCount = (detail.genePhenotypes || [])
        .reduce((total, result) => total + (result.association_count || 0), 0);
      body.append(this.detailDisclosure(
        "Gene–phenotype",
        this.genePhenotypeContent(
          genePhenotypeGenes,
          detail.genePhenotypes || [],
          detail.genePhenotypesLoading,
          detail.genePhenotypesError,
        ),
        {
          status: detail.genePhenotypesLoading
            ? "Loading associations…"
            : (genePhenotypeGenes.length
              ? `${genePhenotypeGenes.length} gene${genePhenotypeGenes.length === 1 ? "" : "s"} · ${associationCount} associations`
              : "No gene annotation"),
        },
      ));
    }

    if (!section) {
      const sampleMetadata = workspace.sample.metadata || {};
      const analysisType = String(sampleMetadata.analysis_type || "").trim().toLowerCase();
      const onlyCase = !analysisType || ["only case", "only cases", "only_case"].includes(analysisType);
      const familyContent = node("div", undefined, "detail-content");
      familyContent.append(
        this.detailCard([
          ["Analysis", sampleMetadata.analysis_type], ["Family / group", sampleMetadata.analysis_id],
          ["Role", sampleMetadata.relationship || workspace.sample.role],
          ["Individual", sampleMetadata.individual_id], ["Sex", sampleMetadata.sex],
          ["Affected", sampleMetadata.affected], ["Father", sampleMetadata.father],
          ["Mother", sampleMetadata.mother],
        ]),
        node("p", "Pedigree and segregation data will be added in this section.", "detail-note"),
      );
      body.append(this.detailDisclosure("Family", familyContent, {
        disabled: onlyCase,
        status: onlyCase ? "Not available for only-case analysis" : "Pedigree planned",
      }));
    }

    if (!section || section === "Variant carriers") {
      body.append(this.detailDisclosure(
        "Variant carriers",
        this.carrierContent(workspace, detail),
        {status: this.carrierStatus(workspace, detail)},
      ));
    }

    if (!section || section === "Population frequencies") {
      const populationGroups = this.populationFrequencyGroups(annotations);
      body.append(this.detailDisclosure(
        "Population frequencies",
        this.populationFrequencyContent(populationGroups, detail),
        {status: this.populationFrequencyStatus(detail, annotations)},
      ));
    }

    if (!section) {
      const predictionFacts = this.damagePredictionFields(annotations);
      body.append(this.detailDisclosure(
        "Damage predictions",
        this.detailCards(predictionFacts.length ? [predictionFacts] : [], fields => fields),
        {status: predictionFacts.length ? `${predictionFacts.length} fields` : "No data"},
      ));

      body.append(this.detailDisclosure(
        "Transcripts",
        this.transcriptCards(annotations),
        {status: `${annotations.length} transcript${annotations.length === 1 ? "" : "s"}`},
      ));
    }
    return panel;
  }

  carrierStatus(workspace, detail) {
    if (detail.carriersLoading) return "Loading…";
    if (detail.carriersError) return "Unavailable";
    const sameRun = (detail.carriers?.same_run || [])
      .filter(carrier => carrier.sample_id !== workspace.sample.sample_id);
    const historical = detail.carriers?.historical || [];
    const sameRunHomozygous = sameRun.filter(carrier => this.carrierIsHomozygous(carrier)).length;
    const historicalHomozygous = historical.filter(carrier => this.carrierIsHomozygous(carrier)).length;
    return `${sameRun.length} current run (${sameRunHomozygous} homozygous) · `
      + `${historical.length} historical (${historicalHomozygous} homozygous)`;
  }

  carrierIsHomozygous(carrier) {
    if (carrier.zygosity) return carrier.zygosity === "homozygous";
    return (carrier.genotypes || []).some(genotype => {
      const alleles = String(genotype).trim().split(/[\/|]/);
      return alleles.length > 1 && alleles[0] !== "0" && alleles[0] !== "."
        && alleles.every(allele => allele === alleles[0]);
    });
  }

  carrierContent(workspace, detail) {
    const content = node("div", undefined, "detail-content carrier-groups");
    if (detail.carriersLoading) {
      content.append(node("p", "Searching indexed runs…", "loading"));
      return content;
    }
    if (detail.carriersError) {
      content.append(node("p", detail.carriersError, "inline-error"));
      return content;
    }
    const sameRun = (detail.carriers?.same_run || [])
      .filter(carrier => carrier.sample_id !== workspace.sample.sample_id);
    const historical = detail.carriers?.historical || [];
    content.append(this.carrierGroup(workspace, "Current run", sameRun, false));
    content.append(this.carrierGroup(workspace, "Historical indexed runs", historical, true));
    return content;
  }

  carrierGroup(workspace, title, carriers, historical) {
    const group = node("section", undefined, "carrier-group");
    group.append(node("h5", title));
    if (!carriers.length) {
      group.append(node("p", "No other carriers found.", "empty"));
      return group;
    }
    const homozygous = carriers.filter(carrier => this.carrierIsHomozygous(carrier));
    const heterozygous = carriers.filter(carrier => carrier.zygosity
      ? carrier.zygosity === "heterozygous" : !this.carrierIsHomozygous(carrier));
    const other = carriers.filter(carrier => carrier.zygosity === "other");
    group.append(
      this.carrierZygosityGroup(workspace, "Homozygous", homozygous, historical),
      this.carrierZygosityGroup(workspace, "Heterozygous", heterozygous, historical),
    );
    if (other.length) group.append(this.carrierZygosityGroup(workspace, "Other or unspecified", other, historical));
    return group;
  }

  carrierZygosityGroup(workspace, title, carriers, historical) {
    const group = node("section", undefined, "carrier-zygosity-group");
    group.append(node("h6", `${title} (${carriers.length})`));
    if (!carriers.length) {
      group.append(node("p", "None", "carrier-empty"));
      return group;
    }
    carriers.forEach(carrier => {
      const button = node("button", undefined, "carrier-sample");
      const label = historical && carrier.run_id
        ? `${carrier.display_name} · ${carrier.run_id}` : carrier.display_name;
      const facts = [
        (carrier.genotypes || []).join(", "),
        carrier.depth !== null && carrier.depth !== undefined ? `DP ${carrier.depth}` : "",
        carrier.allele_fraction !== null && carrier.allele_fraction !== undefined
          ? `VAF ${Number(carrier.allele_fraction).toPrecision(3)}` : "",
      ].filter(Boolean).join(" · ");
      button.append(node("strong", label), node("small", facts || "Carrier"));
      button.title = `Open ${carrier.display_name} at this variant`;
      button.setAttribute("aria-label", `Open ${carrier.display_name} at this variant`);
      button.addEventListener("click", () => this.openCarrierSample(workspace, carrier, historical));
      group.append(button);
    });
    return group;
  }

  async openCarrierSample(workspace, carrier, historical) {
    let targetWorkspace = null;
    if (historical) {
      await this.selectRun(carrier.history_id, carrier.sample_id);
      targetWorkspace = this.workspaces.get(
        `${carrier.history_id}:${carrier.sample_id}`,
      );
    } else {
      const sample = this.samples.find(candidate => candidate.sample_id === carrier.sample_id);
      if (!sample) return;
      await this.openSample(sample);
      targetWorkspace = this.workspaces.get(`${workspace.runId}:${carrier.sample_id}`);
    }
    if (targetWorkspace && carrier.variant_id !== null && carrier.variant_id !== undefined) {
      await this.focusVariantInWorkspace(targetWorkspace, carrier.variant_id);
      await this.loadDetail(targetWorkspace, carrier.variant_id);
    }
  }

  async focusVariantInWorkspace(workspace, variantId) {
    workspace.focusVariantController?.abort();
    workspace.focusVariantController = new AbortController();
    let index = workspace.items.findIndex(item => item.variant_id === variantId);
    if (index < 0) {
      try {
        let item = workspace.allItems?.find(candidate => candidate.variant_id === variantId);
        if (!item) {
          const params = new URLSearchParams({limit: "1", variant_id: String(variantId)});
          if (workspace.sample.paged_variants) params.set("prepared", "true");
          const payload = await this.request(
            `/runs/${encodeURIComponent(workspace.runId)}/samples/${workspace.sample.sample_id}/variants?${params}`,
            {signal: workspace.focusVariantController.signal},
          );
          item = (payload.items || [])[0];
        }
        if (!item) {
          workspace.error = "The selected carrier variant is no longer available in this sample index.";
          return false;
        }
        workspace.items = [item, ...workspace.items.filter(existing => existing.variant_id !== variantId)];
        workspace.pinnedVariantId = variantId;
        index = 0;
      } catch (error) {
        if (error.name !== "AbortError") workspace.error = error.message;
        return false;
      }
    }
    workspace.scrollTop = Math.max(0, (index - 3) * ROW_HEIGHT);
    if (workspace.key === this.activeWorkspace) this.renderWorkspace();
    return true;
  }

  detailDisclosure(title, content, options = {}) {
    const details = node("details", undefined, `detail-disclosure${options.disabled ? " disabled" : ""}`);
    details.dataset.disclosureKey = title;
    const summary = node("summary");
    summary.append(node("strong", title));
    if (options.status) summary.append(node("small", options.status));
    details.open = Boolean(options.open && !options.disabled);
    if (options.disabled) {
      summary.setAttribute("aria-disabled", "true");
      summary.addEventListener("click", event => event.preventDefault());
      summary.addEventListener("keydown", event => event.preventDefault());
    }
    details.append(summary, content);
    return details;
  }

  detailCard(fields) {
    const card = node("dl");
    fields.forEach(([label, fieldValue, filterCode]) => {
      const term = node("dt");
      if (label instanceof Node) term.append(label);
      else term.textContent = label;
      const description = node("dd");
      if (fieldValue instanceof Node) description.append(fieldValue);
      else description.textContent = value(fieldValue);
      if (filterCode) {
        const warning = node("span", "▲", "metric-warning-icon");
        warning.setAttribute("role", "img");
        warning.setAttribute("aria-label", "Quality flag applied");
        description.append(filterTooltip(warning, term.textContent, [["", [filterCode]]]));
      }
      card.append(term, description);
    });
    return card;
  }

  assemblyCoordinateSummary(detail) {
    const projection = detail.liftover || {};
    const original = projection.source || {
      reference_build: detail.reference_build, chromosome: detail.chromosome,
      position: detail.position, reference: detail.reference, alternate: detail.alternate,
    };
    const sourceBuild = String(detail.reference_build).toLowerCase();
    const sourceIs37 = sourceBuild.includes("37") || sourceBuild === "hg19" || sourceBuild === "b37";
    const targetBuild = projection.target_build || (sourceIs37 ? "GRCh38" : "GRCh37");
    const grid = node("div", undefined, "detail-cards variant-summary-grid assembly-coordinate-grid");
    const originalCard = this.detailCard([
      ["Assembly", `${this.assemblyDisplayName(original.reference_build)} · original`],
      ["Chromosome", original.chromosome], ["Position", original.position],
      ["REF", original.reference], ["ALT", original.alternate], ["Type", detail.variant_type],
    ]);
    originalCard.classList.add("assembly-coordinate-card", "original");

    let targetFields;
    if (detail.liftoverLoading) {
      targetFields = [
        ["Assembly", `${this.assemblyDisplayName(targetBuild)} · projected`],
        ["Status", "Resolving…"],
      ];
    } else if (projection.status === "mapped" || projection.status === "same_reference") {
      const target = projection.target || {};
      targetFields = [
        ["Assembly", `${this.assemblyDisplayName(target.reference_build || targetBuild)} · projected`],
        ["Chromosome", target.chromosome], ["Position", target.position],
        ["REF", target.reference], ["ALT", target.alternate],
        ["Status", projection.status === "same_reference" ? "Shared reference" : "Mapped"],
      ];
    } else {
      targetFields = [
        ["Assembly", `${this.assemblyDisplayName(targetBuild)} · projected`],
        ["Status", this.assemblyProjectionStatus(projection.status, detail.liftoverError)],
      ];
    }
    const targetCard = this.detailCard(targetFields);
    targetCard.classList.add("assembly-coordinate-card", "projected");
    if (projection.status && !["mapped", "same_reference"].includes(projection.status)) {
      targetCard.classList.add("projection-unavailable");
    }
    grid.append(originalCard, targetCard);
    return grid;
  }

  assemblyProjectionNote(detail) {
    const projection = detail.liftover || {};
    const note = node("p", undefined, "detail-note assembly-projection-note");
    if (detail.liftoverLoading) {
      note.textContent = "Allele-aware projection is being resolved; the original coordinate remains authoritative.";
      return note;
    }
    if (projection.status === "mapped") {
      note.append(document.createTextNode(
        `${projection.validation?.label || "Allele-aware assembly projection"} · `
        + `${projection.cache === "hit" ? "local cache" : "retrieved now"} · `
      ));
      const link = node("a", "NCBI Variation Services ↗");
      link.href = projection.source_url || "https://www.ncbi.nlm.nih.gov/variation/services/";
      link.target = "_blank";
      link.rel = "noreferrer";
      note.append(link);
      return note;
    }
    note.textContent = projection.message || detail.liftoverError
      || "The alternate assembly coordinate is not available.";
    return note;
  }

  assemblyDisplayName(build) {
    const normalized = String(build || "").toLowerCase();
    if (normalized.includes("37") || normalized === "hg19") return "GRCh37 / hg19";
    if (normalized.includes("38") || normalized === "hg38") return "GRCh38 / hg38";
    return value(build);
  }

  assemblyProjectionStatus(status, error) {
    if (error) return "Temporarily unavailable";
    return ({
      not_mapped: "Not mappable", ambiguous: "Ambiguous mapping",
      unsupported: "Unsupported allele", unavailable: "Temporarily unavailable",
    })[status] || "Not available";
  }

  variantDetailIdentityRow(locus, annotationLabel, options = {}) {
    const row = node(
      "div", undefined,
      `detail-identity-row${options.projected ? " projected" : " original"}`,
    );
    row.append(node("span", this.assemblyDisplayName(locus.reference_build), "detail-build-badge"));
    if (options.status) {
      row.append(node("span", options.status, "detail-coordinate-status"));
      return row;
    }
    const chromosome = String(locus.chromosome || "").replace(/^chr/i, "");
    row.append(node(
      "h4", `chr${chromosome}:${locus.position} ${locus.reference}>${locus.alternate}`,
      "detail-locus",
    ));
    if (annotationLabel) {
      const annotation = node("span", annotationLabel, "detail-annotation");
      if (options.projected) {
        annotation.title = (
          "HGVSc and HGVSp are transcript-level descriptions of the same projected allele; "
          + "they were not generated by a separate VEP reannotation on the target assembly."
        );
      }
      row.append(annotation);
    }
    return row;
  }

  variantDetailAnnotationLabel(annotations = [], representative = null) {
    const annotation = representative || annotations.find(item => item.canonical)
      || annotations.find(item => item.gene || item.hgvsc || item.hgvsp);
    if (!annotation) return "";
    const gene = String(annotation.gene || "").trim();
    const hgvsc = String(this.compactHgvs(annotation.hgvsc, "c.") || "").trim();
    const hgvsp = String(this.compactHgvs(annotation.hgvsp, "p.") || "").trim();
    const coding = [gene, hgvsc].filter(Boolean).join(":");
    return [coding, hgvsp ? `(${hgvsp})` : ""].filter(Boolean).join(" ");
  }

  clinvarSearchUrl(dbsnpIdentifiers = []) {
    const rsid = dbsnpIdentifiers[0];
    return rsid
      ? `https://www.ncbi.nlm.nih.gov/clinvar/?term=${encodeURIComponent(rsid)}`
      : null;
  }

  vcepEvidenceStatus(evidence = {}) {
    const states = {
      NOT_FOUND: "Not found", UNSUPPORTED: "No supported exact match input",
      AMBIGUOUS: "Ambiguous match — no assertion selected", ERROR: "Local dataset unavailable",
    };
    return states[evidence.matching_status] || (evidence.matching_status === "FOUND"
      ? `${(evidence.assertions || []).length} expert assertion(s)` : "Not queried");
  }

  vcepEvidenceContent(evidence = {}) {
    const content = node("div", undefined, "detail-content vcep-evidence-content");
    if (evidence.matching_status === "AMBIGUOUS") {
      content.append(node("p", "The following are unconfirmed candidates from discordant identifiers. No candidate is selected as this variant's classification.", "clinvar-retrieval-note"));
    }
    const assertions = evidence.matching_status === "AMBIGUOUS"
      ? evidence.candidate_assertions || [] : evidence.assertions || [];
    for (const assertion of assertions) {
      const article = node("article", undefined, "vcep-assertion");
      const retraction = assertion.retracted === true ? "RETRACTED"
        : assertion.retracted === false ? "Not retracted (source flag)" : "Unknown — active status not established";
      const classification = assertion.classification || "Classification not reported";
      const heading = node("div", undefined, "clinvar-evidence-heading");
      const classifications = node("div", undefined, "clinvar-classifications");
      const classificationLabel = node(
        "span", classification,
        `clinvar-classification ${this.clinvarClassificationClass(classification)}`,
      );
      classificationLabel.title = classification;
      classifications.append(classificationLabel);
      heading.append(node("strong", "Classification"), classifications);
      article.append(heading);
      article.append(this.detailCard([
        ["Retraction status", retraction], ["Gene", assertion.gene_symbol], ["Gene ID", assertion.gene_id],
        ["Condition", assertion.disease], ["MONDO ID", assertion.disease_id],
        ["MOI", assertion.mode_of_inheritance], ["Expert Panel", assertion.expert_panel],
        ["Affiliation ID", assertion.expert_panel_id], ["Approval Date", assertion.approval_date],
        ["Published Date", assertion.published_date], ["Assertion UUID", assertion.classification_id],
        ["Assertion version", assertion.classification_version || "Unknown"],
        ["Available versions (contents not loaded)", assertion.available_versions?.join(", ") || "Unknown"],
      ]));
      if (assertion.retracted === true) article.setAttribute("data-retracted", "true");
      for (const [status, label] of [["Met", "Applied Evidence Codes (Met)"], ["Not Met", "Applied Evidence Codes (Not Met)"]]) {
        const criteria = (assertion.criteria || []).filter(item => item.status === status);
        article.append(node("h5", label));
        if (!criteria.length) article.append(node("p", "No codes reported"));
        if (status === "Met" && criteria.length) {
          const metCodes = node("div", undefined, "vcep-met-codes");
          for (const criterion of criteria) {
            metCodes.append(node("span", criterion.code + (criterion.strength
              ? ` · source strength suffix: ${criterion.strength}` : " · strength suffix not reported"),
            "clinvar-classification other vcep-met-code"));
          }
          article.append(metCodes);
        } else {
          for (const criterion of criteria) {
            article.append(node("p", criterion.code + (criterion.strength
              ? ` · source strength suffix: ${criterion.strength}` : " · strength suffix not reported")));
          }
        }
      }
      article.append(node("h5", "Summary of interpretation"));
      article.append(node("p", assertion.summary || "Not reported"));
      for (const [label, url] of [["Official ERepo record ↗", assertion.official_url], ["Guideline ↗", assertion.guideline_url]]) {
        if (!/^https:\/\//i.test(url || "")) continue;
        const link = node("a", label, "clinvar-source-link");
        link.href = url; link.target = "_blank"; link.rel = "noopener noreferrer";
        article.append(link);
      }
      content.append(article);
    }
    return content;
  }

  clinvarEvidenceStatus(evidence = {}) {
    const states = {
      NOT_FOUND: "Not found", UNRESOLVED: "Unresolved genomic match",
      AMBIGUOUS: "Ambiguous genomic match", ERROR: "ClinVar Local unavailable",
    };
    if (states[evidence.matching_status]) return states[evidence.matching_status];
    if (evidence.clinical_status === "NO_GERMLINE_CLASSIFICATION") return "No germline classification";
    const review = (evidence.review_statuses || [])[0];
    const starCount = review ? Math.max(0, Math.min(4, Number(review.stars) || 0)) : 0;
    const stars = review && review.stars != null ? `${"★".repeat(starCount)}${"☆".repeat(4 - starCount)}` : "";
    const classifications = evidence.classifications || [];
    if (evidence.has_conflict) return [stars, "Conflicting classifications"].filter(Boolean).join(" · ");
    if (classifications.length) {
      return [stars, classifications.join(" · ")].filter(Boolean).join(" · ");
    }
    if ((evidence.identifiers || []).length) return "Record linked";
    return "Not reported";
  }

  clinvarTableStatus(evidence = {}) {
    if (!evidence.matching_status || evidence.matching_status === "NOT_FOUND") return "—";
    if (evidence.matching_status !== "FOUND") return this.clinvarEvidenceStatus(evidence);
    const abbreviations = {
      pathogenic: "P", "likely pathogenic": "LP", "uncertain significance": "VUS",
      "likely benign": "LB", benign: "B",
    };
    const compact = label => String(label).split("/")
      .map(part => part.trim()).filter(part => !/^not[ _]provided$/i.test(part))
      .map(part => abbreviations[part.toLowerCase()] || part).join("/");
    const breakdown = (evidence.submission_classification_breakdown || [])
      .filter(item => item?.label && compact(item.label) && Number(item.count) > 0);
    if (breakdown.length) {
      return breakdown.map(item => `${compact(item.label)}(${Number(item.count)})`).join(" ");
    }
    if (evidence.has_conflict || Array.isArray(evidence.submission_classification_breakdown)) return "—";
    return (evidence.classifications || []).map(compact).filter(Boolean).join(" ") || "—";
  }

  clinvarEvidenceContent(evidence = {}, databaseIds = {}, searchUrl = null) {
    const content = node("div", undefined, "detail-content clinvar-evidence-content");
    if (evidence.matching_status) {
      if (evidence.matching_status !== "FOUND" || !evidence.classifications?.length) {
        content.append(node("p", this.clinvarEvidenceStatus(evidence), "empty"));
      }
    }
    if (evidence.last_error) content.append(node("p", evidence.last_error, "clinvar-retrieval-note"));
    const identifiers = (evidence.identifiers || []).length
      ? evidence.identifiers : (databaseIds.clinvar || []);
    if (evidence.status === "not_reported" && !identifiers.length) {
      const message = node("p", "No ClinVar assertion was found in the indexed annotation.", "empty");
      content.append(message);
      if (searchUrl) {
        const link = node("a", "Search this variant in ClinVar ↗", "clinvar-source-link");
        link.href = searchUrl;
        link.target = "_blank";
        link.rel = "noopener noreferrer";
        content.append(link);
      }
      return content;
    }
    const heading = node("div", undefined, "clinvar-evidence-heading");
    heading.append(node("strong", "ClinVar classification"));
    const classificationLabels = this.clinvarClassificationLabels(evidence);
    if (classificationLabels.length) {
      const classifications = node("div", undefined, "clinvar-classifications");
      classificationLabels.forEach(classification => {
        classifications.append(node(
          "span", classification,
          `clinvar-classification ${this.clinvarClassificationClass(classification)}`,
        ));
      });
      heading.append(classifications);
    }
    content.append(heading);
    if (!evidence.reviewed_submission_classification_breakdown?.length) {
      content.append(node("p", "No germline submission classifications with at least 1 review star are available.", "detail-note"));
    }
    const identifierRow = node("div", undefined, "clinvar-identifiers");
    if (identifiers.length) {
      identifierRow.append(this.databaseIdentifierLinks("clinvar", identifiers));
    } else if (searchUrl) {
      const link = node("a", "Open ClinVar ↗", "clinvar-source-link");
      link.href = searchUrl;
      link.target = "_blank";
      link.rel = "noopener noreferrer";
      identifierRow.append(link);
    }
    if (identifierRow.childNodes.length) content.append(identifierRow);
    const fields = [];
    const review = this.clinvarReviewStatuses(evidence.review_statuses || []);
    if (review) fields.push(["Germline review", review]);
    if ((evidence.conditions || []).length) {
      const conditions = evidence.conditions.slice(0, 3).join(" · ");
      fields.push(["Conditions", conditions + (evidence.conditions.length > 3 ? ` · +${evidence.conditions.length - 3} more on ClinVar` : "")]);
    }
    if ((evidence.last_evaluated || []).length) fields.push(["Last evaluated", evidence.last_evaluated.join(" · ")]);
    if (evidence.submission_count != null || evidence.submitter_count != null) {
      const submissions = evidence.submission_count != null ? `${evidence.submission_count} submissions` : "";
      const submitters = evidence.submitter_count != null ? `${evidence.submitter_count} submitters` : "";
      fields.push(["Submissions", [submissions, submitters].filter(Boolean).join(" · ")]);
    }
    if (evidence.record_updated) fields.push(["Record updated", evidence.record_updated]);
    if (evidence.most_recent_submission) fields.push(["Most recent submission", evidence.most_recent_submission]);
    if ((evidence.oncogenicity || []).length) fields.push(["Oncogenicity", evidence.oncogenicity.join(" · ")]);
    const oncReview = this.clinvarReviewStatuses(evidence.oncogenicity_review_statuses || []);
    if (oncReview) fields.push(["Oncogenicity review", oncReview]);
    if ((evidence.somatic_clinical_impact || []).length) {
      fields.push(["Somatic clinical impact", evidence.somatic_clinical_impact.join(" · ")]);
    }
    const somaticReview = this.clinvarReviewStatuses(evidence.somatic_review_statuses || []);
    if (somaticReview) fields.push(["Somatic review", somaticReview]);
    if (fields.length) content.append(this.detailCard(fields));
    if (evidence.submissions_error) content.append(node("p", evidence.submissions_error));
    if (evidence.submissions?.length || evidence.submissions_next_offset != null) {
      content.append(this.clinvarSubmissionsDisclosure(evidence));
    }
    return content;
  }

  clinvarClassificationLabels(evidence = {}) {
    const breakdown = (evidence.reviewed_submission_classification_breakdown || [])
      .filter(item => item?.label && Number(item.count) > 0)
      .map(item => `${item.label} (${Number(item.count)})`);
    return breakdown;
  }

  clinvarSubmissionPreview(row) {
    const card = node("article", undefined, "clinvar-submission-preview");
    const header = node("div", undefined, "clinvar-submission-heading");
    const submitter = node("strong", row.submitter || "Submitter not reported");
    submitter.title = submitter.textContent;
    header.append(submitter, this.databaseIdentifierLinks("clinvar", [row.scv]));
    const classification = node("div", undefined, "clinvar-submission-heading");
    const label = row.clinical_significance
      || (row.oncogenicity ? `Oncogenicity: ${row.oncogenicity}` : "")
      || (row.somatic_clinical_impact ? `Somatic clinical impact: ${row.somatic_clinical_impact}` : "")
      || "Classification not reported";
    const significance = node("span", label, `clinvar-classification ${this.clinvarClassificationClass(label)}`);
    significance.title = label;
    classification.append(significance);
    const review = this.clinvarReviewStatuses([{label: row.review_status || "Review not reported", stars: row.stars}]);
    const stars = review.querySelector(".clinvar-review-stars");
    stars.title = row.review_status || "Review not reported";
    classification.append(stars);
    const condition = node("p", row.condition_name || row.submitted_condition || "Condition not reported");
    condition.title = condition.textContent;
    card.append(header, classification, condition, node("small", `Last evaluated: ${row.last_evaluated || "Not reported"}`));
    return card;
  }

  clinvarSubmissionsDisclosure(evidence) {
    const content = node("div", undefined, "detail-content");
    const list = node("div", undefined, "clinvar-submissions-scroll");
    list.tabIndex = 0;
    list.setAttribute("role", "region");
    list.setAttribute("aria-label", "ClinVar submissions");
    (evidence.submissions || []).forEach(row => list.append(this.clinvarSubmissionPreview(row)));
    const progress = node("p", "", "detail-note");
    progress.setAttribute("role", "status");
    const retry = node("button", "Retry loading submissions");
    retry.type = "button";
    retry.hidden = true;
    content.append(list, progress, retry);
    const total = evidence.submission_interpretation_count ?? evidence.submission_count ?? evidence.submissions?.length ?? 0;
    const disclosure = this.detailDisclosure("Submissions", content, {status: `${total}`});
    disclosure.classList.add("clinvar-submissions-disclosure");
    const workspace = this.workspaces.get(this.activeWorkspace);
    const variantId = workspace?.detail?.variant_id;
    let loading = false;
    const load = async () => {
      if (loading || !workspace || workspace.detail?.clinvar_evidence !== evidence) return;
      loading = true;
      retry.hidden = true;
      try {
        while (evidence.submissions_next_offset != null) {
          const offset = evidence.submissions_next_offset;
          progress.textContent = `Loading submissions… ${evidence.submissions?.length || 0} / ${total}`;
          const next = await this.request(
            `/runs/${encodeURIComponent(workspace.runId)}/samples/${workspace.sample.sample_id}/variants/${variantId}/clinvar-submissions?offset=${offset}&limit=500`,
            {cache: "no-store", signal: workspace.detailController?.signal},
          );
          if (workspace.detail?.clinvar_evidence !== evidence || !disclosure.isConnected) return;
          const page = next;
          if (page.snapshot_id !== evidence.snapshot_id) {
            await this.loadDetail(workspace, variantId, {refresh: true});
            return;
          }
          if (page.submissions_error) throw new Error(page.submissions_error);
          if (page.submissions_next_offset != null && page.submissions_next_offset <= offset) {
            throw new Error("Unable to load the next submissions page.");
          }
          const rows = page.submissions || [];
          evidence.submissions = [...(evidence.submissions || []), ...rows];
          evidence.submissions_next_offset = page.submissions_next_offset;
          rows.forEach(row => list.append(this.clinvarSubmissionPreview(row)));
        }
        progress.textContent = "";
      } catch (error) {
        if (error.name !== "AbortError") {
          progress.textContent = error.message;
          retry.hidden = false;
        }
      } finally { loading = false; }
    };
    disclosure.addEventListener("toggle", () => { if (disclosure.open) load(); });
    retry.addEventListener("click", load);
    return disclosure;
  }

  clinvarSourceInformation(evidence = {}) {
    const provenance = evidence.provenance || {};
    const information = node("span", undefined, "clinvar-source-information");
    const button = node("button", "i", "gene-evidence-information-button");
    button.type = "button";
    button.setAttribute("aria-label", "About the ClinVar snapshot");
    button.setAttribute("aria-describedby", "clinvar-snapshot-tooltip");
    button.addEventListener("click", event => { event.preventDefault(); event.stopPropagation(); });
    const tooltip = node("span", undefined, "clinvar-source-tooltip");
    tooltip.id = "clinvar-snapshot-tooltip";
    tooltip.setAttribute("role", "tooltip");
    tooltip.append(node("span", evidence.snapshot_id ? "Local ClinVar snapshot" : "Local ClinVar snapshot unavailable"));
    const imported = new Date(provenance.imported_at || "");
    tooltip.append(node("span", `Snapshot updated: ${Number.isNaN(imported.getTime()) ? "Not available" : imported.toLocaleString()}`));
    const release = provenance.clinvar_version || provenance.release_version;
    if (release) tooltip.append(node("span", `ClinVar version: ${release}`));
    information.append(button, tooltip);
    return information;
  }

  vcepSourceInformation(evidence = {}) {
    const provenance = evidence.provenance || {};
    const information = node("span", undefined, "clinvar-source-information");
    const button = node("button", "i", "gene-evidence-information-button");
    button.type = "button";
    button.setAttribute("aria-label", "About the ClinGen VCEP snapshot");
    button.setAttribute("aria-describedby", "clingen-vcep-snapshot-tooltip");
    button.addEventListener("click", event => { event.preventDefault(); event.stopPropagation(); });
    const tooltip = node("span", undefined, "clinvar-source-tooltip");
    tooltip.id = "clingen-vcep-snapshot-tooltip";
    tooltip.setAttribute("role", "tooltip");
    tooltip.append(node("span", evidence.snapshot_id ? "Local ClinGen VCEP snapshot" : "Local ClinGen VCEP snapshot unavailable"));
    const imported = new Date(provenance.imported_at || "");
    tooltip.append(node("span", `Snapshot updated: ${Number.isNaN(imported.getTime()) ? "Not available" : imported.toLocaleString()}`));
    information.append(button, tooltip);
    return information;
  }

  clinvarReviewStatuses(statuses = []) {
    if (!statuses.length) return null;
    const list = node("div", undefined, "clinvar-review-statuses");
    statuses.forEach(status => {
      const row = node("span", undefined, "clinvar-review-status");
      const stars = Math.max(0, Math.min(4, Number(status.stars) || 0));
      const rating = node("span", status.stars == null ? "Stars not reported" : `${"★".repeat(stars)}${"☆".repeat(4 - stars)}`, "clinvar-review-stars");
      rating.setAttribute("aria-label", status.stars == null ? "Stars not reported" : `${stars} of 4 ClinVar review stars`);
      row.append(rating, node("span", status.label));
      list.append(row);
    });
    return list;
  }

  clinvarClassificationClass(classification) {
    const value = String(classification || "").toLowerCase();
    if (value.includes("conflict")) return "conflicting";
    if (value.includes("pathogenic") && !value.includes("likely")) return "pathogenic";
    if (value.includes("likely pathogenic")) return "likely-pathogenic";
    if (value.includes("uncertain") || value.includes("vus")) return "uncertain";
    if (value.includes("likely benign")) return "likely-benign";
    if (value.includes("benign")) return "benign";
    return "other";
  }

  externalDatabaseLabel(label, url, title) {
    const link = node("a", undefined, "database-label-link");
    link.href = url;
    link.target = "_blank";
    link.rel = "noopener noreferrer";
    link.title = `${title} (new tab)`;
    link.setAttribute("aria-label", `${title} in a new tab`);
    link.append(node("span", label), node("span", "↗", "external-link-icon"));
    return link;
  }

  databaseIdentifierLinks(database, identifiers = []) {
    const container = node("span", undefined, "database-identifiers");
    if (!identifiers.length) {
      container.textContent = "—";
      return container;
    }
    identifiers.forEach(identifier => {
      const link = node("a", identifier, "database-identifier-link");
      if (database === "dbsnp") {
        link.href = `https://www.ncbi.nlm.nih.gov/snp/${encodeURIComponent(identifier)}`;
      } else if (database === "clinvar") {
        const directIdentifier = /^(?:VCV\d+(?:\.\d+)?|\d+)$/i.test(identifier);
        const rcvIdentifier = /^RCV\d+(?:\.\d+)?$/i.test(identifier);
        link.href = directIdentifier
          ? `https://www.ncbi.nlm.nih.gov/clinvar/variation/${encodeURIComponent(identifier)}/`
          : rcvIdentifier
            ? `https://www.ncbi.nlm.nih.gov/clinvar/${encodeURIComponent(identifier)}/`
            : `https://www.ncbi.nlm.nih.gov/clinvar/?term=${encodeURIComponent(identifier)}`;
      } else if (database === "clingen") {
        link.href = `https://reg.clinicalgenome.org/redmine/projects/registry/genboree_registry/by_caid?caid=${encodeURIComponent(identifier)}`;
      }
      link.target = "_blank";
      link.rel = "noopener noreferrer";
      link.title = `Open ${identifier} in a new tab`;
      link.setAttribute("aria-label", `Open ${identifier} in a new tab`);
      link.append(node("span", "↗", "external-link-icon"));
      container.append(link);
    });
    return container;
  }

  genePhenotypeGenes(annotations) {
    const genes = new Map();
    annotations.forEach(annotation => {
      const symbol = String(annotation.gene || "").trim();
      if (!symbol || symbol === "-") return;
      const key = symbol.toUpperCase();
      if (!genes.has(key)) {
        genes.set(key, {symbol, hgnc: new Set(), ensembl: new Set(), entrez: new Set()});
      }
      const gene = genes.get(key);
      const fields = annotation.metadata?.fields || {};
      const hgncId = String(fields.HGNC_ID || fields.HGNC || "").trim();
      if (hgncId) gene.hgnc.add(`HGNC:${hgncId.replace(/^HGNC:/i, "")}`);
      Object.entries(fields).forEach(([fieldName, fieldValue]) => {
        if (!/^(Gene|Gene_ID|Ensembl_Gene_ID|EntrezGene)$/i.test(fieldName)) return;
        String(fieldValue || "").split(/[,&]/).forEach(identifier => {
          const normalized = identifier.trim();
          if (/^ENSG\d+(?:\.\d+)?$/i.test(normalized)) gene.ensembl.add(normalized.split(".")[0]);
          if (/^\d+$/.test(normalized)) gene.entrez.add(normalized);
        });
      });
    });
    return Array.from(genes.values(), gene => ({
      symbol: gene.symbol,
      hgnc: Array.from(gene.hgnc)[0] || "",
      ensembl: Array.from(gene.ensembl)[0] || "",
      entrez: Array.from(gene.entrez)[0] || "",
    })).sort((left, right) => left.symbol.localeCompare(right.symbol));
  }

  genePhenotypeResources(gene) {
    const symbol = encodeURIComponent(gene.symbol);
    const hgnc = encodeURIComponent(gene.hgnc);
    const resources = [
      {
        name: "ClinGen", description: "Curated gene–disease validity",
        url: `https://search.clinicalgenome.org/kb/gene-validity?page=1&search=${symbol}&size=25`,
        sourceMatchers: ["clingen", "clinical genome resource"],
      },
      {
        name: "GenCC", description: "Gene–disease validity submissions",
        url: gene.hgnc ? `https://thegencc.org/genes/${hgnc}/disease` : "https://thegencc.org/",
        aggregate: true,
      },
      {
        name: "OMIM", description: "Mendelian gene and phenotype catalogue",
        url: `https://www.omim.org/search?index=entry&search=${symbol}`,
        sourceMatchers: ["omim"],
      },
      {
        name: "Orphanet", description: "Rare disease associations",
        url: `https://www.orpha.net/en/disease/gene/${symbol}`,
        sourceMatchers: ["orphanet"],
      },
      {
        name: "Gene2Phenotype", description: "Expert-curated monogenic disease models",
        url: `https://www.ebi.ac.uk/gene2phenotype/search?query=${symbol}`,
        sourceMatchers: ["gene2phenotype", "gene2 phenotype", "g2p"],
      },
      {
        name: "PanelApp", description: "Diagnostic panels and phenotypes",
        url: `https://panelapp.genomicsengland.co.uk/panels/entities/${symbol}`,
        sourceMatchers: ["panelapp", "panel app", "genomics england"],
      },
      {
        name: "DECIPHER", description: "Clinical gene and phenotype evidence",
        url: `https://www.deciphergenomics.org/gene/${symbol}/overview/clinical-info`,
        sourceMatchers: ["decipher"],
      },
      {
        name: "Monarch", description: "Integrated genotype–phenotype knowledge",
        url: gene.hgnc ? `https://monarchinitiative.org/${hgnc}` : "",
      },
      {
        name: "Human Phenotype Ontology", description: "Gene-associated HPO phenotypes",
        url: gene.entrez ? `https://hpo.jax.org/browse/gene/${encodeURIComponent(gene.entrez)}` : "",
      },
      {
        name: "GeneReviews", description: "Clinical disease summaries",
        url: `https://www.ncbi.nlm.nih.gov/books/?term=${symbol}%20GeneReviews`,
      },
      {
        name: "Open Targets", description: "Target–disease associations",
        url: gene.ensembl
          ? `https://platform.opentargets.org/target/${encodeURIComponent(gene.ensembl)}/associations`
          : "",
      },
      {
        name: "Clinical Genomic Database", description: "Disease and clinical-actionability links",
        url: `https://research.nhgri.nih.gov/CGD/view/?g=${symbol}`,
        sourceMatchers: ["clinical genomic database", "cgd"],
      },
      {
        name: "MalaCards", description: "Aggregated human disease associations",
        url: `https://www.malacards.org/search/results?q=${symbol}`,
      },
    ];
    return resources.filter(resource => resource.url);
  }

  genePhenotypeSourceMatches(resource, sourceName) {
    const source = String(sourceName || "").trim().toLowerCase();
    return Boolean(source) && (resource.sourceMatchers || []).some(matcher => (
      source.includes(String(matcher).toLowerCase())
    ));
  }

  genePhenotypeAssertionUrl(assertion, gene) {
    const reportUrl = String(assertion.report_url || "").trim();
    if (/^https?:\/\//i.test(reportUrl)) return reportUrl;
    const resources = this.genePhenotypeResources(gene);
    const resource = resources.find(item => (
      !item.aggregate && this.genePhenotypeSourceMatches(item, assertion.source)
    ));
    return resource?.url || resources.find(item => item.aggregate)?.url || "https://thegencc.org/";
  }

  genePhenotypeSourcePriority(sourceName) {
    const source = String(sourceName || "").trim().toLowerCase();
    if (source.includes("clingen") || source.includes("clinical genome resource")) return 0;
    if (source.includes("omim")) return 1;
    if (source.includes("gene2phenotype") || source.includes("gene2 phenotype") || source === "g2p") return 2;
    if (source.includes("panelapp") || source.includes("panel app") || source.includes("genomics england")) return 3;
    if (source.includes("orphanet")) return 4;
    return 100;
  }

  genePhenotypeEvidenceAssertions(association) {
    const assertions = [...(association.assertions || [])];
    const omimId = (association.original_disease_ids || []).find(identifier => /^OMIM:\d+$/i.test(identifier));
    if (omimId && !assertions.some(assertion => /omim/i.test(assertion.source || ""))) {
      assertions.push({
        source: "OMIM",
        classification: "Evidence not imported",
        report_url: `https://www.omim.org/entry/${encodeURIComponent(omimId.split(":")[1])}`,
      });
    }
    return assertions.sort((left, right) => {
      const priority = this.genePhenotypeSourcePriority(left.source)
        - this.genePhenotypeSourcePriority(right.source);
      return priority || String(left.source || "").localeCompare(String(right.source || ""));
    });
  }

  genePhenotypeContent(genes, results = [], loading = false, error = "") {
    const content = node("div", undefined, "detail-content gene-phenotype-content");
    if (!genes.length) {
      content.append(node("p", "No gene annotation is available for this variant.", "empty"));
      return content;
    }
    genes.forEach(gene => {
      const section = node("section", undefined, "gene-phenotype-gene");
      const heading = node("div", undefined, "gene-phenotype-heading");
      heading.append(node("h5", gene.symbol));
      const identifiers = [gene.hgnc, gene.ensembl, gene.entrez && `NCBI Gene:${gene.entrez}`].filter(Boolean);
      if (identifiers.length) heading.append(node("small", identifiers.join(" · ")));
      const information = node("span", undefined, "gene-evidence-information");
      const informationButton = node("button", "i", "gene-evidence-information-button");
      informationButton.type = "button";
      informationButton.setAttribute("aria-label", "About external gene–disease evidence");
      const informationText = node(
        "span",
        "External evidence links are starting points for review; gene–disease validity and inheritance must be assessed in their original source.",
        "gene-evidence-information-text",
      );
      informationText.setAttribute("role", "tooltip");
      information.append(informationButton, informationText);
      heading.append(information);
      const result = results.find(item => String(item.gene).toUpperCase() === gene.symbol.toUpperCase());
      const resultError = result?.error || error;
      const resultReady = !resultError && result?.cache?.status === "ready";
      section.append(heading);
      if (resultError) section.append(node("p", resultError, "inline-error"));
      else if (!resultReady) {
        section.append(node(
          "p",
          loading ? "Preparing the local gene–phenotype knowledge cache…" : "Knowledge cache not available.",
          "loading",
        ));
      } else {
        section.append(this.genePhenotypeAssociations(
          result.associations || [], gene, result.gene_constraint, result.dosage_sensitivity,
        ));
      }
      if (result?.cache?.updated_at) {
        section.append(node("small", `Knowledge cache updated: ${result.cache.updated_at}`, "gene-cache-date"));
      }
      content.append(section);
    });
    return content;
  }

  geneDiseaseMechanism(mechanism = {}, constraint = {}, dosage = {}) {
    const details = node("details", undefined, "detail-disclosure gene-disease-mechanisms");
    const summary = document.createElement("summary");
    const records = mechanism.records || [];
    const status = String(mechanism.status || "unknown");
    const value = status === "conflicting"
      ? "Conflicting G2P records"
      : status === "supported"
        ? String(mechanism.value || "Unknown")
        : status === "uncertain" ? "Low-confidence evidence only" : "Not available";
    const summaryValue = {
      "loss of function": "LOF",
      "gain of function": "GOF",
      "dominant negative": "DN",
    }[value.toLowerCase()] || value;
    const result = node("span", summaryValue, `gene-mechanism-value ${status}`);
    result.title = `Gene2Phenotype: ${value}`;
    summary.append(
      node("strong", "Disease mechanism", "gene-knowledge-label"),
      result,
    );
    const content = node("div", undefined, "detail-content gene-mechanism-content");

    const g2p = node("section", undefined, "gene-mechanism-source");
    const g2pHeading = node("div", undefined, "gene-mechanism-source-heading");
    g2pHeading.append(node("strong", "Gene2Phenotype"), node("small", "Disease-specific mechanism"));
    g2pHeading.append(node("span", value, `gene-mechanism-value ${status}`));
    g2p.append(g2pHeading);
    if (records.length) {
      const recordList = node("div", undefined, "gene-mechanism-record-list");
      records.forEach(record => {
        const recordRow = node("div", undefined, "gene-mechanism-record");
        const link = node("a", `${record.mechanism || "Unknown"} · ${record.id || "G2P"} ↗`);
        link.href = record.url;
        link.target = "_blank";
        link.rel = "noopener noreferrer";
        const metadata = [
          record.confidence && `confidence: ${record.confidence}`,
          record.allelic_requirement && `allelic requirement: ${record.allelic_requirement}`,
          record.variant_consequence && `consequence: ${record.variant_consequence}`,
          record.category && `category: ${record.category}`,
          record.support && `support: ${record.support}`,
          record.publications && `publications: ${record.publications}`,
          record.last_reviewed && `reviewed: ${record.last_reviewed}`,
        ].filter(Boolean);
        recordRow.append(link);
        if (metadata.length) recordRow.append(node("small", metadata.join(" · ")));
        recordList.append(recordRow);
      });
      g2p.append(recordList);
    } else {
      g2p.append(node("p", "No matched disease-specific G2P record.", "empty"));
    }
    content.append(g2p, this.geneConstraintEvidence(constraint), this.geneDosageEvidence(dosage));
    details.append(summary, content);
    return details;
  }

  geneConstraintEvidence(constraint = {}) {
    const section = node("section", undefined, "gene-mechanism-source");
    const heading = node("div", undefined, "gene-mechanism-source-heading");
    heading.append(node("strong", "gnomAD constraint"), node("small", "Gene-level selection constraint"));
    if (constraint.source_url) {
      const link = node("a", `${constraint.source || "gnomAD"} ↗`, "gene-knowledge-source-link");
      link.href = constraint.source_url;
      link.target = "_blank";
      link.rel = "noopener noreferrer";
      heading.append(link);
    }
    section.append(heading);
    if (constraint.status !== "ready") {
      section.append(node(
        "p",
        constraint.refreshing ? "Retrieving gnomAD constraint data…" : "No gnomAD constraint data available.",
        constraint.refreshing ? "loading" : "empty",
      ));
      return section;
    }
    const table = node("table", undefined, "gnomad-constraint-table");
    const header = node("tr");
    ["Transcript", "LOEUF", "pLI", "LoF o/e", "Mis o/e", "Mis Z", "Syn o/e", "Decile"].forEach(label => header.append(node("th", label)));
    const head = node("thead"); head.append(header); table.append(head);
    const body = node("tbody");
    (constraint.transcripts || [constraint]).forEach(transcript => {
      const row = node("tr");
      const name = node("td", transcript.transcript_id || "—");
      name.title = [transcript.canonical ? "Canonical" : "", transcript.mane_select ? "MANE Select" : "",
        ...(transcript.constraint_flags || []), ...(transcript.gene_flags || [])].filter(Boolean).join(" · ");
      row.append(name);
      for (const [key, metric] of [["loeuf"], ["pli"], ["lof_oe", "lof"], ["missense_oe", "mis"],
        ["missense_z"], ["synonymous_oe", "syn"], ["decile"]]) {
        const details = transcript[metric] || {};
        const cell = node("td", this.frequencyNumber(transcript[key] ?? (metric ? details.oe : null)));
        if (metric) cell.title = `Observed/expected: ${this.frequencyNumber(details.obs)}/${this.frequencyNumber(details.exp)}; CI: ${this.frequencyNumber(details["oe_ci.lower"])}–${this.frequencyNumber(details["oe_ci.upper"])}`;
        if (key === "decile") cell.title = `Rank: ${this.frequencyNumber(transcript.rank)}`;
        row.append(cell);
      }
      body.append(row);
    });
    table.append(body);
    const tableContainer = node("div", undefined, "gene-constraint-table-container");
    tableContainer.tabIndex = 0;
    tableContainer.setAttribute("role", "region");
    tableContainer.setAttribute("aria-label", "gnomAD transcript constraint table");
    tableContainer.append(table);
    section.append(tableContainer, node("small", "Statistical constraint supports interpretation; it does not establish LoF, GoF or DN disease mechanisms.", "gene-mechanism-note"));
    return section;
  }

  geneConstraintMetricLabel(label, help) {
    const term = node("dt");
    term.append(node("span", label));
    const information = node("span", undefined, "constraint-metric-information");
    const button = node("button", "i", "constraint-metric-information-button");
    button.type = "button";
    button.setAttribute("aria-label", `About ${label}`);
    const tooltip = node("span", help, "constraint-metric-information-text");
    tooltip.setAttribute("role", "tooltip");
    information.append(button, tooltip);
    term.append(information);
    return term;
  }

  geneDosageEvidence(dosage = {}) {
    const section = node("section", undefined, "gene-mechanism-source");
    const heading = node("div", undefined, "gene-mechanism-source-heading");
    heading.append(node("strong", "ClinGen dosage sensitivity"), node("small", "Gene-level dosage evidence"));
    if (dosage.source_url) {
      const link = node("a", "ClinGen ↗", "gene-knowledge-source-link");
      link.href = dosage.source_url;
      link.target = "_blank";
      link.rel = "noopener noreferrer";
      heading.append(link);
    }
    section.append(heading);
    if (dosage.status !== "ready") {
      section.append(node("p", "No ClinGen dosage sensitivity record available.", "empty"));
      return section;
    }
    const list = node("div", undefined, "gene-dosage-list");
    [
      ["Haploinsufficiency", dosage.haploinsufficiency || {}],
      ["Triplosensitivity", dosage.triplosensitivity || {}],
    ].forEach(([label, item]) => {
      const row = node("div", undefined, "gene-dosage-row");
      const title = node("div", undefined, "gene-dosage-title");
      title.append(node("strong", label), node("span", `Score ${item.score || "—"}`, "gene-dosage-score"));
      row.append(title, node("small", item.description || "No assessment description."));
      if (item.disease_id && !/^MONDO:/i.test(item.disease_id)) {
        row.append(this.geneDiseaseIdentifier(item.disease_id));
      }
      if ((item.pmids || []).length) {
        const publications = node("div", undefined, "gene-dosage-publications");
        item.pmids.forEach(rawPmid => {
          const pmid = String(rawPmid).replace(/^PMID:/i, "");
          const link = node("a", `PMID:${pmid} ↗`);
          link.href = `https://pubmed.ncbi.nlm.nih.gov/${encodeURIComponent(pmid)}/`;
          link.target = "_blank";
          link.rel = "noopener noreferrer";
          publications.append(link);
        });
        row.append(publications);
      }
      list.append(row);
    });
    section.append(list);
    if (dosage.last_evaluated) section.append(node("small", `Last evaluated: ${dosage.last_evaluated}`, "gene-cache-date"));
    return section;
  }

  geneDiseasePhenotypicFeatures(association) {
    const features = association.phenotypic_features || [];
    const details = node("details", undefined, "detail-disclosure gene-phenotypic-features");
    const summary = document.createElement("summary");
    summary.append(
      node("strong", "Phenotypic features", "gene-knowledge-label"),
      node("small", `${features.length} HPO term${features.length === 1 ? "" : "s"}`),
    );
    details.append(summary);
    const list = node("div", undefined, "detail-content gene-phenotypic-feature-list");
    if (!features.length) {
      list.append(node("p", "No disease-specific HPO annotations matched.", "empty"));
      details.append(list);
      return details;
    }
    features.forEach(feature => {
      const row = node("div", undefined, "gene-phenotypic-feature");
      const link = node("a", feature.name || feature.id);
      link.href = `https://hpo.jax.org/browse/term/${encodeURIComponent(feature.id)}`;
      link.target = "_blank";
      link.rel = "noopener noreferrer";
      link.title = `Open ${feature.id} in HPO`;
      const metadata = [feature.id];
      if ((feature.frequencies || []).length) metadata.push(`frequency ${feature.frequencies.join(" · ")}`);
      if ((feature.onsets || []).length) metadata.push(`onset ${feature.onsets.join(" · ")}`);
      row.append(link, node("small", metadata.join(" · ")));
      if (feature.negative) row.append(node("span", "Excluded", "gene-feature-negative"));
      list.append(row);
    });
    details.append(list);
    return details;
  }

  geneDiseaseIdentifier(identifier) {
    const value = String(identifier || "").trim();
    const mondo = value.match(/^MONDO:(\d+)$/i);
    const omim = value.match(/^(?:OMIM|MIM):(\d+)$/i);
    const orphanet = value.match(/^(?:ORPHA|ORPHANET):(\d+)$/i);
    let url = "";
    let source = "other";
    if (mondo) {
      url = `https://monarchinitiative.org/disease/MONDO:${mondo[1]}`;
      source = "mondo";
    } else if (omim) {
      url = `https://www.omim.org/entry/${omim[1]}`;
      source = "omim";
    } else if (orphanet) {
      url = `https://www.orpha.net/en/disease/detail/${orphanet[1]}`;
      source = "orphanet";
    }
    const element = node(url ? "a" : "span", undefined, `gene-disease-identifier ${source}`);
    element.append(node("span", value));
    if (url) {
      element.href = url;
      element.target = "_blank";
      element.rel = "noopener noreferrer";
      element.title = `Open ${value} in its source database`;
      element.setAttribute("aria-label", `Open ${value} in its source database (new tab)`);
      element.append(node("span", "↗", "external-link-icon"));
    }
    return element;
  }

  geneDiseaseIdentifiers(association) {
    const identifiers = Array.from(new Set([
      association.disease_id,
      ...(association.original_disease_ids || []),
    ].filter(Boolean)));
    const container = node("div", undefined, "gene-disease-identifiers");
    const values = node("div", undefined, "gene-annotation-values");
    identifiers.forEach(identifier => values.append(this.geneDiseaseIdentifier(identifier)));
    (association.icd_codes || []).forEach(code => values.append(this.geneDiseaseCode(code)));
    container.append(node("span", "Disease databases", "gene-disease-identifiers-label"), values);
    return container;
  }

  geneDiseaseCode(code = {}) {
    const system = String(code.system || "ICD");
    const value = String(code.code || "");
    const sourceClass = system === "ICD-11" ? "icd11" : "icd10";
    const mappingClass = String(code.mapping_kind || "undetermined");
    const element = node(
      code.source_url ? "a" : "span", undefined,
      `gene-disease-identifier ${sourceClass} ${mappingClass}`,
    );
    element.append(node("span", `${system}: ${value}`));
    if (mappingClass !== "exact") {
      element.append(node("span", "≈", "gene-disease-mapping-indicator"));
    }
    const details = [
      code.mapping_relation,
      code.icd_relation,
      code.validation_status && `Status: ${code.validation_status}`,
      code.orpha_id && `Mapped from ${code.orpha_id}`,
      code.source && `Source: ${code.source}`,
    ].filter(Boolean);
    element.title = details.join(" · ");
    if (code.source_url) {
      element.href = code.source_url;
      element.target = "_blank";
      element.rel = "noopener noreferrer";
      element.setAttribute("aria-label", `Open ${system} code ${value} in its source database (new tab)`);
      element.append(node("span", "↗", "external-link-icon"));
    }
    return element;
  }

  geneDiseaseInheritance(values = []) {
    const row = node("div", undefined, "gene-disease-inheritance");
    row.append(node("span", "Inheritance", "gene-inheritance-label"));
    const annotations = node("div", undefined, "gene-annotation-values");
    values.forEach(value => annotations.append(node("strong", value, "gene-inheritance-value")));
    row.append(annotations);
    return row;
  }

  genePhenotypeAssociations(associations, gene, constraint = {}, dosage = {}) {
    const container = node("div", undefined, "gene-phenotype-associations");
    if (!associations.length) {
      container.append(
        this.geneDiseaseMechanism({}, constraint, dosage),
        node("p", "No phenotype association was found in the local knowledge cache.", "empty"),
      );
      return container;
    }
    associations.forEach(association => {
      const card = node("details", undefined, "detail-disclosure gene-phenotype-association");
      card.dataset.disclosureKey = `gene-phenotype:${gene.symbol}:${association.disease_id || association.disease || "Unnamed phenotype"}`;
      const heading = node("summary", undefined, "gene-phenotype-association-heading");
      const headingTools = node("div", undefined, "gene-association-heading-tools");
      headingTools.append(
        node("span", association.strongest_classification || "Unclassified", "gene-evidence-badge"),
        this.geneAssociationEvidenceSummary(association, constraint, dosage),
      );
      heading.append(
        node("strong", association.disease || "Unnamed phenotype"),
        headingTools,
      );
      const content = node("div", undefined, "detail-content gene-phenotype-association-content");
      card.append(heading);
      const identifiers = [association.disease_id, ...(association.original_disease_ids || [])].filter(Boolean);
      if (identifiers.length || (association.icd_codes || []).length) content.append(this.geneDiseaseIdentifiers(association));
      if ((association.inheritance || []).length) {
        content.append(this.geneDiseaseInheritance(association.inheritance));
      }
      content.append(
        this.geneDiseaseMechanism(association.molecular_mechanism, constraint, dosage),
        this.geneDiseasePhenotypicFeatures(association),
      );
      const assertions = this.genePhenotypeEvidenceAssertions(association);
      const sources = node("details", undefined, "detail-disclosure gene-evidence-sources");
      const sourceSummary = document.createElement("summary");
      sourceSummary.append(
        node("strong", "Supporting databases", "gene-knowledge-label"),
        node("small", `${assertions.length} source${assertions.length === 1 ? "" : "s"}`),
      );
      const sourceList = node("div", undefined, "detail-content gene-evidence-source-list");
      assertions.forEach(assertion => {
        const row = node("div", undefined, "gene-evidence-source-row");
        const source = node("a", undefined, "gene-evidence-source-link");
        source.href = this.genePhenotypeAssertionUrl(assertion, gene);
        source.target = "_blank";
        source.rel = "noopener noreferrer";
        source.title = `Open ${assertion.source || "source"} evidence (new tab)`;
        source.setAttribute("aria-label", `Open ${assertion.source || "source"} evidence in a new tab`);
        source.append(
          node("span", assertion.source || "Unspecified source"),
          node("span", "↗", "external-link-icon"),
        );
        row.append(
          source,
          node("span", assertion.classification || "Unclassified", "gene-evidence-badge"),
        );
        sourceList.append(row);
      });
      sources.append(sourceSummary, sourceList);
      content.append(sources);
      card.append(content);
      card.querySelectorAll("details").forEach(section => {
        section.dataset.disclosureKey = `${card.dataset.disclosureKey}:${section.querySelector("summary strong")?.textContent}`;
      });
      container.append(card);
    });
    return container;
  }

  geneAssociationEvidenceSummary(association = {}, constraint = {}, dosage = {}) {
    const information = node("span", undefined, "gene-association-summary");
    const button = node("button", "i", "gene-association-summary-button");
    button.type = "button";
    button.setAttribute("aria-label", `Evidence summary for ${association.disease || "this association"}`);
    const tooltip = node("span", undefined, "gene-association-summary-tooltip");
    tooltip.setAttribute("role", "tooltip");
    tooltip.append(node("strong", "Evidence summary"));
    const mechanism = association.molecular_mechanism || {};
    const mechanismValue = mechanism.status === "conflicting"
      ? "Conflicting G2P records"
      : mechanism.status === "supported"
        ? mechanism.value
        : mechanism.status === "uncertain" ? "Low-confidence evidence" : "Not available";
    const dosageParts = [];
    if (dosage.status === "ready") {
      dosageParts.push(`HI score ${dosage.haploinsufficiency?.score || "—"}`);
      dosageParts.push(`TS score ${dosage.triplosensitivity?.score || "—"}`);
    }
    const constraintParts = [];
    if (constraint.status === "ready") {
      if (constraint.loeuf !== null && constraint.loeuf !== undefined) constraintParts.push(`LOEUF ${constraint.loeuf}`);
      if (constraint.pli !== null && constraint.pli !== undefined) constraintParts.push(`pLI ${constraint.pli}`);
    }
    const rows = [
      ["Disease validity", association.strongest_classification || "Unclassified"],
      ["Inheritance", (association.inheritance || []).join(" · ") || "Not available"],
      ["G2P mechanism", mechanismValue || "Not available"],
      ["ClinGen dosage", dosageParts.join(" · ") || "Not available"],
      ["gnomAD constraint", constraintParts.join(" · ") || (constraint.refreshing ? "Loading…" : "Not available")],
    ];
    const grid = node("span", undefined, "gene-association-summary-grid");
    rows.forEach(([label, fieldValue]) => {
      grid.append(node("span", label, "gene-association-summary-label"), node("span", fieldValue));
    });
    tooltip.append(
      grid,
      node(
        "small",
        "G2P is disease-specific; ClinGen dosage and gnomAD constraint are gene-level context.",
      ),
    );
    information.append(button, tooltip);
    return information;
  }

  detailCards(items, fields) {
    const cards = node("div", undefined, "detail-cards");
    if (!items.length) {
      cards.append(node("p", "No data available.", "empty"));
      return cards;
    }
    items.forEach(item => cards.append(this.detailCard(fields(item))));
    return cards;
  }

  transcriptCards(annotations) {
    const cards = this.detailCards(annotations, annotation => [
      ["Gene", annotation.gene],
      ["Transcript", annotation.transcript],
      ["HGVSc", this.compactHgvs(annotation.hgvsc, "c.")],
      ["HGVSp", this.compactHgvs(annotation.hgvsp, "p.")],
      ["Consequence", annotation.consequence],
      ["Exon / intron", annotation.exon_intron],
      ["ClinVar", annotation.clinical_significance],
      ["Canonical", annotation.canonical ? "yes" : "no"],
    ]);
    cards.classList.add("transcript-cards");
    cards.querySelectorAll("dl").forEach(card => card.classList.add("transcript-card"));
    return cards;
  }

  sampleEvidenceContent(calls, detail) {
    const content = node("div", undefined, "detail-cards sample-evidence-grid");
    if (!calls.length) {
      content.append(node("p", "No data available.", "empty"));
      return content;
    }
    calls.forEach(call => {
      const callBlock = node("section", undefined, "sample-evidence-call");
      const quality = calls.length === 1 ? detail.quality_evidence : undefined;
      const metrics = {
        ...(call.metadata?.site_metrics ?? {
          ...detail.metadata?.original_vcf?.info,
          ...detail.metadata?.quality_metrics,
        }),
        ...quality?.site_metrics,
      };
      callBlock.append(this.detailCard(this.callDetailFields(call, quality)));
      const additional = this.additionalQualityFields(call, quality, metrics);
      if (additional.length) {
        callBlock.append(
          node("h6", "Additional info", "additional-format-heading"),
          this.detailCard(additional),
        );
      }
      content.append(callBlock);
    });
    return content;
  }

  callDetailFields(call, quality) {
    const format = call.metadata?.format || {};
    const sampleFilter = quality?.sample_filter ?? format.FT;
    const genotypeFlags = new Set(filterCodes(sampleFilter));
    const warning = code => genotypeFlags.has(code) ? code : undefined;
    const review = filterCodes(quality?.review ?? format.QC_REVIEW);
    const referenceDepth = firstEvidence(call.reference_depth, format.RD, format.RO);
    const alternateDepth = firstEvidence(call.alternate_depth, format.AO);
    const vaf = formatVaf(firstEvidence(call.allele_fraction, quality?.allele_balance));
    const sampleMapQ = firstEvidence(format.MapQ, format.MAPQ, format.MQ, format.MMQ);
    return [
      ["Genotype", call.genotype], ["Genotype quality (GQ)", call.genotype_quality, warning("QC_LOW_GQ")],
      ["Zygosity", call.zygosity], ["Phasing", call.genotype ? (call.phased ? "Phased" : "Unphased") : undefined],
      ["Total depth (DP)", firstEvidence(call.depth, format.DP), warning("QC_LOW_DP")],
      ["Reference reads (RD)", referenceDepth],
      ["Variant allele fraction (VAF)", vaf, warning("QC_LOW_AF")],
      ["Alternate reads (AD)", alternateDepth, warning("QC_LOW_ALT_DEPTH")],
      ...(sampleMapQ === undefined ? [] : [["Sample mapping quality (MapQ)", sampleMapQ]]),
      ["Genotype filter (FT)", this.qualityFilterBadge(sampleFilter, "Genotype filter")],
      ...(review.length ? [["QC review", filterTooltip(node("span", review.join(" · ")), "QC review", [["", review]])]] : []),
      ["Site filter", this.qualityFilterBadge(quality?.site_filter ?? call.filter_status, "Site filter")],
    ];
  }

  qualityFilterBadge(raw, label) {
    const codes = filterCodes(raw);
    const status = codes.length ? "FILTER" : (String(raw ?? "").trim().toUpperCase() === "PASS" ? "PASS" : "—");
    const badge = node("span", status, "detail-filter-status");
    badge.dataset.status = status;
    badge.setAttribute("aria-label", `${label}: ${status === "—" ? "not recorded" : status}`);
    const message = codes.length ? undefined : status === "PASS" ? "VCF reports PASS." : "No filter result recorded.";
    return filterTooltip(badge, label, [["", codes]], message);
  }

  additionalQualityFields(call, quality, metrics) {
    const format = call.metadata?.format || {};
    const coreFormatKeys = new Set([
      "GT", "DP", "AD", "RD", "AF", "GQ", "FT", "QC_REVIEW",
      "BASEQUAL", "BASEQ", "BQ", "MBQ", "ABQ", "QB", "MAPQ", "MQ", "MMQ",
    ]);
    const activeFilters = new Set(filterCodes(quality?.site_filter ?? call.filter_status));
    const additional = [
      ["Variant quality (QUAL)", call.quality],
      ["QC status", firstEvidence(quality?.status)?.replace(/_/g, " ")],
      ["Unavailable site metrics", firstEvidence(quality?.missing_site_metrics)],
      ["Unavailable sample metrics", firstEvidence(quality?.missing_sample_metrics)],
      ...SITE_QUALITY_FIELDS.map(([key, label, filter]) => [
        label, firstEvidence(metrics[key]),
        activeFilters.has(filter) ? filter : undefined,
      ]),
    ].filter(([, fieldValue]) => firstEvidence(fieldValue) !== undefined);
    return additional.concat(Object.entries(format)
      .filter(([key, fieldValue]) => {
        const normalized = key.toUpperCase();
        if (coreFormatKeys.has(normalized) || firstEvidence(fieldValue) === undefined) return false;
        if (normalized === "RO" && String(fieldValue) === String(call.reference_depth)) return false;
        if (normalized === "AO" && String(fieldValue) === String(call.alternate_depth)) return false;
        return true;
      })
      .sort(([left], [right]) => {
        const leftRank = FORMAT_FIELD_ORDER.indexOf(left.toUpperCase());
        const rightRank = FORMAT_FIELD_ORDER.indexOf(right.toUpperCase());
        return (leftRank < 0 ? 999 : leftRank) - (rightRank < 0 ? 999 : rightRank);
      })
      .map(([key, fieldValue]) => {
        const normalized = key.toUpperCase();
        return [
          FORMAT_FIELD_LABELS[normalized] || key,
          this.formatFieldValue(normalized, fieldValue),
        ];
      }));
  }

  formatFieldValue(key, fieldValue) {
    const parts = String(fieldValue).split(",");
    if (key === "SB" && parts.length === 4) {
      return `REF forward: ${parts[0]} · REF reverse: ${parts[1]} · ALT forward: ${parts[2]} · ALT reverse: ${parts[3]}`;
    }
    if (key === "SAC" && parts.length > 1 && parts.length % 2 === 0) {
      return parts.map((part, index) => {
        const allele = Math.floor(index / 2);
        const alleleLabel = allele === 0 ? "REF" : `ALT ${allele}`;
        return `${alleleLabel} ${index % 2 === 0 ? "forward" : "reverse"}: ${part}`;
      }).join(" · ");
    }
    if (["F1R2", "F2R1"].includes(key) && parts.length > 1) {
      return parts.map((part, index) => `${index === 0 ? "REF" : `ALT ${index}`}: ${part}`).join(" · ");
    }
    return parts.length > 1 ? parts.join(" · ") : String(fieldValue);
  }

  annotationMetadataFields(annotations, matches) {
    const collected = new Map();
    annotations.forEach(annotation => {
      const fields = annotation.metadata?.fields || {};
      Object.entries(fields).forEach(([key, fieldValue]) => {
        if (!matches(key) || fieldValue === null || fieldValue === undefined || fieldValue === "") return;
        if (!collected.has(key)) collected.set(key, new Set());
        collected.get(key).add(String(fieldValue).replace(/%3D/gi, "="));
      });
    });
    return Array.from(collected, ([key, values]) => [key, Array.from(values).join(" · ")]);
  }

  populationFrequencyGroups(annotations) {
    const maximum = new Set(
      annotations.map(annotation => annotation.population_af)
        .filter(fieldValue => fieldValue !== null && fieldValue !== undefined && fieldValue !== "")
        .map(String)
    );
    const fields = maximum.size ? [["AF_max", Array.from(maximum).join(" · ")]] : [];
    fields.push(...this.annotationMetadataFields(annotations, key => {
      const normalized = key.toUpperCase();
      return normalized !== "MAX_AF" && (
        normalized === "AF" || normalized === "MAX_AF_POPS"
        || normalized.endsWith("_AF") || normalized.includes("AF_POPMAX")
      );
    }));
    const grouped = new Map();
    fields.forEach(field => {
      const database = this.frequencyDatabase(field[0]);
      if (!grouped.has(database)) grouped.set(database, []);
      grouped.get(database).push(field);
    });
    const order = ["VEP summary", "gnomAD", "1000 Genomes", "ExAC", "ESP", "TOPMed", "ALFA", "Other"];
    return order.filter(database => grouped.has(database))
      .map(database => ({
        database,
        fields: grouped.get(database).map(([fieldName, fieldValue]) => [
          this.populationFrequencyLabel(database, fieldName),
          this.populationFrequencyValue(fieldName, fieldValue),
        ]),
      }));
  }

  frequencyDatabase(fieldName) {
    const normalized = fieldName.toUpperCase();
    if (normalized === "AF_MAX" || normalized.startsWith("MAX_AF")) return "VEP summary";
    if (normalized.includes("GNOMAD")) return "gnomAD";
    if (normalized.includes("EXAC")) return "ExAC";
    if (normalized.includes("TOPMED")) return "TOPMed";
    if (normalized.includes("ALFA")) return "ALFA";
    if (normalized.includes("ESP") || ["AA_AF", "EA_AF"].includes(normalized)) return "ESP";
    if (["AF", "AFR_AF", "AMR_AF", "EAS_AF", "EUR_AF", "SAS_AF"].includes(normalized)) {
      return "1000 Genomes";
    }
    return "Other";
  }

  populationFrequencyLabel(database, fieldName) {
    const normalized = fieldName.toUpperCase();
    if (database === "VEP summary") {
      return normalized === "AF_MAX" ? "Max AF" : "Population";
    }
    let code = normalized;
    let scope = "";
    if (database === "gnomAD") {
      if (code.startsWith("GNOMADE_")) scope = "Exomes";
      if (code.startsWith("GNOMADG_")) scope = "Genomes";
      code = code.replace(/^GNOMAD[EG]_/, "");
    } else if (database === "ExAC") {
      code = code.replace(/^EXAC(?:_ADJ)?_/, "");
    } else if (database === "ESP") {
      code = code.replace(/^ESP_/, "");
    } else if (database === "TOPMed") {
      code = code.replace(/^TOPMED_/, "");
    } else if (database === "ALFA") {
      code = code.replace(/^ALFA_/, "");
    }
    code = code.replace(/_AF$/, "");
    const population = POPULATION_LABELS[code] || this.readableFieldName(code);
    return scope ? `${scope} · ${population}` : population;
  }

  populationFrequencyValue(fieldName, fieldValue) {
    if (fieldName.toUpperCase() !== "MAX_AF_POPS") return fieldValue;
    return String(fieldValue).split(/[,&]/).map(rawPopulation => {
      const token = rawPopulation.trim();
      if (!token) return "";
      if (/^gnomAD[eg]_/i.test(token)) {
        return this.populationFrequencyLabel("gnomAD", `${token}_AF`);
      }
      return this.populationName(token);
    }).filter(Boolean).join(" · ");
  }

  populationName(populationId) {
    const normalized = String(populationId || "").toUpperCase();
    const sex = /_(XX|XY)$/.exec(normalized)?.[1] || "";
    const population = normalized.replace(/_(XX|XY)$/, "").replace(/^GNOMAD[EG]_/, "");
    const label = POPULATION_LABELS[population] || this.readableFieldName(population);
    return `${label}${sex ? ` (${sex})` : ""}`;
  }

  readableFieldName(fieldName) {
    return String(fieldName).replace(/_/g, " ").toLowerCase()
      .replace(/(^|\s)\S/g, character => character.toUpperCase());
  }

  referenceToolConfiguration(referenceBuild) {
    const build = String(referenceBuild || "").trim().toLowerCase();
    if (["grch37", "hg19", "b37", "hs37d5", "human_g1k_v37"].some(name => build.includes(name))) {
      return {
        referenceBuild: "GRCh37",
        tools: {gnomad: {dataset: "gnomad_r2_1", version: "2.1.1"}},
      };
    }
    if (["grch38", "hg38", "b38", "hs38dh"].some(name => build.includes(name))) {
      return {
        referenceBuild: "GRCh38",
        tools: {gnomad: {dataset: "gnomad_r4", version: "4.1.1"}},
      };
    }
    return null;
  }

  externalVariantTool(detail, toolName) {
    const reference = this.referenceToolConfiguration(detail.reference_build);
    const tool = reference?.tools?.[toolName];
    if (!tool) return null;
    const chromosome = String(detail.chromosome || "").replace(/^chr/i, "");
    const variantParts = [chromosome, detail.position, detail.reference, detail.alternate];
    if (variantParts.some(part => part === null || part === undefined || part === "")) return null;
    const variantId = variantParts.map(part => encodeURIComponent(String(part))).join("-");
    if (toolName === "gnomad") {
      return {
        ...tool,
        referenceBuild: reference.referenceBuild,
        url: `https://gnomad.broadinstitute.org/variant/${variantId}?dataset=${tool.dataset}`,
      };
    }
    return null;
  }

  populationFrequencyContent(groups, detail) {
    const content = node("div", undefined, "detail-content population-frequency-groups");
    const directFrequency = this.gnomadFrequencyCard(detail);
    if (directFrequency) content.append(directFrequency);
    if (!groups.length && !directFrequency) {
      content.append(node("p", "No data available.", "empty"));
      return content;
    }
    const renderGroup = group => {
      const card = node("section", undefined, "frequency-group");
      const heading = node("h5");
      const externalTool = group.database === "gnomAD" ? this.externalVariantTool(detail, "gnomad") : null;
      if (externalTool) {
        const link = node("a", undefined, "frequency-external-link");
        link.href = externalTool.url;
        link.target = "_blank";
        link.rel = "noopener noreferrer";
        link.title = `Open this ${externalTool.referenceBuild} variant in gnomAD ${externalTool.version} (new tab)`;
        link.setAttribute(
          "aria-label",
          `Open this ${externalTool.referenceBuild} variant in gnomAD ${externalTool.version} in a new tab`,
        );
        link.append(
          node("span", "gnomAD"),
          node("small", `v${externalTool.version}`, "frequency-tool-version"),
          node("span", "↗", "external-link-icon"),
        );
        heading.append(link);
      } else {
        heading.textContent = group.database;
      }
      card.append(heading, this.detailCard(group.fields));
      return card;
    };
    const summaryGroup = groups.find(group => group.database === "VEP summary");
    const additionalGroups = groups.filter(group => group.database !== "VEP summary");
    if (summaryGroup) {
      const summaryFields = summaryGroup.fields.filter(([label]) => ["Max AF", "Population"].includes(label));
      const additionalSummaryFields = summaryGroup.fields.filter(([label]) => !["Max AF", "Population"].includes(label));
      if (summaryFields.length) {
        const summaryCard = node("section", undefined, "frequency-group frequency-summary");
        summaryCard.append(node("h5", "VEP summary"), this.detailCard(summaryFields));
        content.append(summaryCard);
      }
      if (additionalSummaryFields.length) {
        additionalGroups.unshift({...summaryGroup, fields: additionalSummaryFields});
      }
    }
    const hiddenGroups = additionalGroups.filter(group => !(directFrequency && group.database === "gnomAD"));
    if (hiddenGroups.length) {
      const additionalContent = node("div", undefined, "detail-content population-frequency-groups");
      hiddenGroups.forEach(group => additionalContent.append(renderGroup(group)));
      content.append(this.detailDisclosure(
        "Additional VEP, gnomAD and 1000 Genomes data",
        additionalContent,
      ));
    }
    return content;
  }

  populationFrequencyStatus(detail, annotations) {
    if (detail.gnomadFrequencyLoading) return "Retrieving gnomAD…";
    const candidates = [];
    const addFrequency = (rawValue, source = "", population = "") => {
      if (rawValue === null || rawValue === undefined || rawValue === "") return;
      String(rawValue).split(" · ").forEach(value => {
        const frequency = Number(value.trim());
        if (Number.isFinite(frequency) && frequency >= 0 && frequency <= 1) {
          candidates.push({frequency, source, population});
        }
      });
    };
    annotations.forEach(annotation => {
      addFrequency(annotation.population_af);
      Object.entries(annotation.metadata?.fields || {}).forEach(([name, value]) => {
        const normalized = name.toUpperCase();
        const gnomadMatch = /^GNOMAD[EG]_(.+)_AF$/.exec(normalized);
        if (gnomadMatch || normalized === "GNOMAD_AF") {
          const population = gnomadMatch ? this.populationName(gnomadMatch[1]) : "Overall";
          addFrequency(value, "gnomAD", population);
        } else if (normalized === "AF" || /^(AFR|AMR|EAS|EUR|SAS)_AF$/.test(normalized)) {
          const populationCode = normalized === "AF" ? "AF" : normalized.slice(0, -3);
          addFrequency(value, "1000G", this.populationName(populationCode));
        }
      });
    });
    const frequency = detail.gnomadFrequency || {};
    const datasets = frequency.datasets || {};
    const populationDataset = ["joint", "genomes", "exomes"]
      .map(product => datasets[product]?.populations)
      .find(populations => populations?.some(population => population.af !== null && population.af !== undefined));
    (populationDataset || frequency.populations || []).forEach(population => {
      addFrequency(population.af, "gnomAD", this.populationName(population.id));
    });
    addFrequency(frequency.af, "gnomAD", "Overall");
    addFrequency(frequency.max_population_af, "gnomAD");
    if (!candidates.length) return "Not found";
    const maximum = candidates.reduce((best, candidate) =>
      candidate.frequency > best.frequency
        || (candidate.frequency === best.frequency && candidate.source && !best.source)
        ? candidate : best);
    const source = maximum.source
      ? ` (${maximum.source}${maximum.population ? ` · ${maximum.population}` : ""})`
      : "";
    return `Max AF: ${this.frequencyNumber(maximum.frequency)}${source}`;
  }

  gnomadFrequencyCard(detail) {
    const frequency = detail.gnomadFrequency;
    const card = node("section", undefined, "frequency-group frequency-direct gnomad-compact");
    const heading = node("h5");
    const link = node("a", `gnomAD v${frequency?.release || "4.1.1"} · GRCh38 ↗`, "frequency-external-link");
    link.href = frequency?.source_url || "https://gnomad.broadinstitute.org/";
    link.target = "_blank";
    link.rel = "noopener noreferrer";
    heading.append(link);
    card.append(heading);
    if (!frequency?.datasets) {
      card.append(node("small", detail.gnomadFrequencyLoading ? "Retrieving gnomAD…"
        : frequency?.message || frequency?.error || detail.gnomadFrequencyError || "No frequency data available.", "detail-note"));
      return card;
    }
    const products = ["joint", "exomes", "genomes"];
    const table = node("table", undefined, "gnomad-frequency-table");
    const header = node("tr");
    ["", "Joint", "Exomes", "Genomes"].forEach(text => header.append(node("th", text)));
    const head = node("thead"); head.append(header); table.append(head);
    const body = node("tbody");
    const rows = [
      ["Filter", data => data.presence === "NOT_OBSERVED" ? "No variant" : data.filter || "—"],
      ["AC/AN", data => this.countRatio(data.ac, data.an)],
      ["AF", data => this.frequencyNumber(data.af)],
      ["FAF95", data => this.frequencyNumber(data.grpmax_faf95)],
      ["Hom", data => this.frequencyNumber(data.ac_hom)],
    ];
    rows.forEach(([label, format]) => {
      const row = node("tr");
      const term = node("th", label); term.scope = "row";
      if (label === "FAF95") term.title = "Official Grpmax FAF95 across eligible ancestry groups; distinct from maximum observed AF.";
      row.append(term);
      products.forEach(product => {
        const data = frequency.datasets[product] || {};
        const cell = node("td", format(data));
        if (label === "Filter") {
          cell.dataset.filter = data.presence === "NOT_OBSERVED" ? "absent" : data.filter === "PASS" ? "pass" : "other";
          cell.title = [...(data.filters || []), ...(data.flags || []), ...(frequency.variant_flags || [])].join(" · ");
        }
        if (label === "FAF95") cell.title = `Group: ${data.grpmax_faf95_population || "unavailable"}; FAF99: ${this.frequencyNumber(data.grpmax_faf99)}`;
        if (label === "Hom" && data.ac_hemi !== null && data.ac_hemi !== undefined) cell.title = `Hemi: ${data.ac_hemi}`;
        row.append(cell);
      });
      body.append(row);
    });
    table.append(body); card.append(table);
    if (frequency.region_coverage) {
      const coverage = frequency.region_coverage;
      const descriptions = Object.entries(coverage.datasets || {}).map(([name, data]) => {
        const metrics = data.mean_min == null || data.over_20_min == null ? ""
          : `; min depth ${Number(data.mean_min).toFixed(1)}×; min ≥20× ${Math.round(data.over_20_min * 100)}%`;
        return `${name}: ${String(data.status || "unavailable").toLowerCase()}${metrics}`;
      });
      const note = node("small", `Surrounding coverage · GRCh38 ${coverage.chromosome}:${coverage.start}–${coverage.stop}`
        + ` · ${descriptions.join(" · ") || String(coverage.status || "unavailable").toLowerCase()}`
        + " · Site AN unavailable; absence unverified.", "detail-note");
      note.title = Object.values(coverage.datasets || {}).map(data => data.source).filter(Boolean).join(" · ")
        + (coverage.error ? ` · ${coverage.error}` : "");
      card.append(note);
    }
    const disclosure = node("details", undefined, "gnomad-populations");
    const summary = node("summary");
    summary.append(node("strong", "Population details", "gene-knowledge-label"));
    disclosure.append(summary);
    const controls = node("div", undefined, "gnomad-population-controls");
    const select = node("select"); select.setAttribute("aria-label", "gnomAD population dataset");
    for (const [subset, prefix] of [["all", ""], ["non_ukb", "non-UKB · "]]) {
      if (subset !== "all" && !frequency.subsets?.[subset]?.datasets) continue;
      products.forEach(product => {
        const option = node("option", prefix + product[0].toUpperCase() + product.slice(1));
        option.value = subset + ":" + product; select.append(option);
      });
    }
    const stratum = node("select"); stratum.setAttribute("aria-label", "Population sex stratum");
    [["all", "All"], ["XX", "XX"], ["XY", "XY"]].forEach(([key, label]) => {
      const option = node("option", label); option.value = key; stratum.append(option);
    });
    const extras = node("input"); extras.type = "checkbox";
    const extrasLabel = node("label"); extrasLabel.append(extras, "FAF99 / Hemi");
    controls.append(select, stratum, extrasLabel);
    const populationTable = node("table", undefined, "gnomad-population-table");
    const render = () => {
      populationTable.replaceChildren();
      const [subset, product] = select.value.split(":");
      const source = subset === "all" ? frequency : frequency.subsets[subset];
      const populations = source?.datasets?.[product]?.populations || [];
      const thead = node("thead"), titles = node("tr");
      const columns = [["Pop", "id"], ["AC", "ac"], ["AN", "an"], ["AF", "af"], ["FAF95", "faf95"], ["Hom", "ac_hom"]];
      if (extras.checked) columns.push(["FAF99", "faf99"], ["Hemi", "ac_hemi"]);
      columns.forEach(([label]) => titles.append(node("th", label)));
      thead.append(titles); populationTable.append(thead);
      const tbody = node("tbody");
      populations.filter(population => {
        const sex = /(?:^|_)(XX|XY)$/.exec(population.id)?.[1];
        return stratum.value === "all" ? !sex : sex === stratum.value;
      }).forEach(population => {
        const row = node("tr");
        columns.forEach(([, key]) => row.append(node("td", key === "id"
          ? this.populationName(population.id) : this.frequencyNumber(population[key]))));
        tbody.append(row);
      });
      if (!tbody.children.length) {
        const row = node("tr"), cell = node("td", "No population data"); cell.colSpan = columns.length;
        row.append(cell); tbody.append(row);
      }
      populationTable.append(tbody);
    };
    select.addEventListener("change", render); stratum.addEventListener("change", render); extras.addEventListener("change", render);
    render();
    disclosure.append(controls, populationTable); card.append(disclosure);
    if (frequency.partial) card.append(node("small", "Incomplete retrieval; retry available.", "inline-error"));
    if (frequency.subset_errors?.non_ukb) card.append(node("small", "Non-UKB subset unavailable; full-cohort data retained.", "inline-error"));
    return card;
  }

  frequencyNumber(rawValue) {
    if (rawValue === null || rawValue === undefined || rawValue === "") return "—";
    const numberValue = Number(rawValue);
    if (!Number.isFinite(numberValue)) return String(rawValue);
    if (numberValue !== 0 && Math.abs(numberValue) < 0.0001) return numberValue.toExponential(3);
    return numberValue.toLocaleString(undefined, {maximumSignificantDigits: 6});
  }

  frequencyPercent(rawValue) {
    if (rawValue === null || rawValue === undefined || rawValue === "") return "—";
    return `${(Number(rawValue) * 100).toLocaleString(undefined, {maximumFractionDigits: 1})}%`;
  }

  countRatio(numerator, denominator) {
    const format = rawValue => (
      rawValue === null || rawValue === undefined
        ? "—" : Number(rawValue).toLocaleString()
    );
    return `${format(numerator)} / ${format(denominator)}`;
  }

  damagePredictionFields(annotations) {
    const proteinImpact = /SIFT|POLYPHEN|LRT|MUTATIONTASTER|MUTATIONASSESSOR|FATHMM|PROVEAN|VEST4|METASVM|METALR|M[-_]?CAP|REVEL|MUTPRED|MVP|MPC|PRIMATEAI|DEOGEN2|ALOFT|ALPHAMISSENSE|CLINPRED|BAYESDEL|RELIABILITY_INDEX/i;
    const generalImpact = /CADD|DANN|EIGEN|GENOCANYON|LINSIGHT|FITCONS/i;
    const splicing = /SPLICEAI|GENESPLICER|MAXENTSCAN|SPLICEREGION|SPLICE_REGION/i;
    const conservation = /GERP(?:\+\+)?|PHYLOP|PHASTCONS|SIPHY|BSTATISTIC/i;
    return this.annotationMetadataFields(
      annotations,
      key => [proteinImpact, generalImpact, splicing, conservation].some(pattern => pattern.test(key)),
    );
  }

  setRoute(runId, sampleId, options = {}) {
    if (!runId) return;
    const params = new URLSearchParams({run: runId});
    if (sampleId !== null) params.set("sample", String(sampleId));
    if (options.view) params.set("view", options.view);
    if (options.variantId) params.set("variant", String(options.variantId));
    const next = `#${this.routePrefix}?${params}`;
    if (window.location.hash !== next) window.history.replaceState(null, "", next);
  }

  async restoreRoute() {
    const hash = window.location.hash;
    if (!hash.startsWith(`#${this.routePrefix}`)) return;
    const params = new URLSearchParams(hash.includes("?") ? hash.split("?")[1] : "");
    const runId = params.get("run");
    const sampleId = params.get("sample");
    const view = params.get("view");
    const variantId = params.get("variant");
    if (runId && this.runs.some(run => run.history_id === runId)) {
      if (this.selectedRun !== runId || !this.samples.length) await this.selectRun(runId, sampleId);
      else if (sampleId) {
        const sample = this.samples.find(item => item.sample_id === Number(sampleId));
        if (sample) await this.openSample(sample, false);
      }
      if (["igv", "clinical"].includes(view) && sampleId && variantId) {
        const source = this.workspaces.get(`${runId}:${Number(sampleId)}`);
        if (source) {
          await this.loadDetail(source, Number(variantId));
          if (source.detail && !source.detail.error) {
            if (view === "igv") this.openIgvWorkspace(source, source.detail);
            else this.openClinicalWorkspace(source, source.detail);
          }
        }
      }
    }
  }
}

if (!customElements.get("variant-browser")) customElements.define("variant-browser", VariantBrowser);

export {VariantBrowser};
