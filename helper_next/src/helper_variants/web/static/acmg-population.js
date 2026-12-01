// Shared frequency evaluator embedded in BA1, BS1 and PM2 criterion tabs.
import {renderPopulationPolicy} from "./acmg-policy.js?v=20261119-vcep-completion-1";
import {renderFrequencyChart} from "./acmg-frequency-chart.js?v=20261126-fixed-populations-1";
const el = (tag, text, className = "") => {
  const node = document.createElement(tag);
  if (text !== undefined) node.textContent = text;
  node.className = className;
  return node;
};
const labels = {MET: "Soddisfatto", NOT_MET: "Non soddisfatto", NOT_EVALUABLE: "Non valutabile",
  EXCLUDED: "Escluso dal profilo", SUPERSEDED: "Già coperto da BA1"};
const checkLabels = {PASS: "Superato", WARNING: "Con avvisi", BLOCKED: "Bloccato", SKIPPED: "Non eseguito"};
const checkMarks = {PASS: "✓", WARNING: "⚠", BLOCKED: "×", SKIPPED: "–"};
const display = value => value === null || value === undefined ? "—"
  : typeof value === "number" && Number.isFinite(value) && !Number.isInteger(value)
  ? String(Number(value.toPrecision(6))) : String(value);
const warningText = warning => warning.startsWith("SOTTOPOPOLAZIONE SOPRA SOGLIA PM2: ")
  ? warning.split(". Avviso non bloccante: ")[0] : warning;
const datasetLabel = name => ({joint: "Joint", exomes: "Exome", genomes: "Genome", v2_1_1_exomes: "Exome v2.1.1 non-cancer", v3_1_2_genomes: "Genome v3.1.2 non-cancer", historical_non_cancer: "Entrambi i dataset non-cancer"}[name] || name);
const thresholdChanges = new EventTarget();
const disclosure = title => {
  const details = el("details", undefined, "gene-evidence-sources");
  details.append(el("summary", title));
  return details;
};

function renderEvaluability(check) {
  const section = el("div", undefined, "population-checklist");
  section.dataset.populationEvaluability = check.status;
  const summary = {EVALUABLE: "Valutabile", NOT_EVALUABLE: "Non valutabile",
    NOT_APPLICABLE: "Non applicabile", REVIEW: "Da verificare"}[check.status];
  const list = el("ol", undefined, "population-checklist-steps");
  list.setAttribute("aria-label", `Valutabilità · ${summary}`);
  for (const step of check.steps) {
    const item = el("li", undefined, "population-checklist-step");
    item.dataset.checkStatus = step.status;
    item.dataset.checkStep = step.id;
    item.setAttribute("aria-label", `${step.label} · ${checkLabels[step.status]}`);
    const blocking = step.id === check.blocked_at && check.blocking_reason;
    const icon = el("span", blocking ? "⛔" : checkMarks[step.status]);
    if (blocking) {
      item.title = blocking;
      item.setAttribute("aria-label", `${step.label} · Bloccato · ${blocking}`);
    }
    icon.setAttribute("aria-hidden", "true");
    item.append(icon, el("span", step.label));
    list.append(item);
  }
  section.append(list);
  const stop = check.steps.find(step => step.id === check.blocked_at);
  if (stop?.text) section.append(el("p", stop.text, "detail-note"));
  return section;
}

export function mountPopulationEvaluator(container, {code, selection, call, onApply, onUpdate, embedded = false}) {
  container.classList.add("classification-population");
  let closed = false, controller, current, contextKey;
  const heading = el("h5", "Valutazione automatica");
  const status = el("p", "Caricamento dati disponibili…", "detail-note"); status.setAttribute("role", "status");
  const content = el("div");
  const actions = el("div", undefined, "classification-actions");
  const refresh = el("button", "Acquisisci dati gnomAD"); refresh.type = "button";
  const apply = el("button", "Usa esito delle frequenze", "primary"); apply.type = "button"; apply.disabled = true;
  apply.dataset.populationApply = code;
  actions.append(refresh, apply);
  if (!embedded) container.append(heading);
  container.append(status, content, actions,
    el("p", "Sostituisce BA1, BS1 e PM2; conferma con Salva classificazione.", "detail-note"));
  const render = data => {
    content.replaceChildren();
    const profile = data.profile;
    if (!embedded) {
      const policy = el("div");
      renderPopulationPolicy(policy, data.population_policy);
      content.append(policy);
    }
    contextKey = data.threshold_settings?.context_key;
    status.textContent = profile?.policy_type === "LOCAL_STANDARD"
      ? `Standard locale modificabile · gnomAD ${data.release || "non disponibile"}`
      : profile?.policy_type === "LOCAL_OVERRIDE" ? `Soglie personalizzate gene–fenotipo · ${profile.version} · gnomAD ${data.release || "non disponibile"}`
      : profile?.policy_type === "GENERAL_ACMG"
      ? `Regola generale ACMG/ClinGen · BA1 · gnomAD ${data.release || "non disponibile"}. BS1 e PM2 richiedono soglie specifiche della malattia.`
      : profile ? `${data.population_policy?.policy_type === "VCEP" ? "" : `${profile.label || profile.id} · v${profile.version} · `}gnomAD ${data.release || "non disponibile"}`
        : data.policy_coverage?.reason || "Soglie cliniche validate non disponibili per il contesto selezionato.";
    status.hidden = embedded && data.population_policy?.policy_type === "VCEP";
    const otherCriteria = disclosure("Altri criteri"); otherCriteria.dataset.populationOtherCriteria = "";
    for (const row of data.results) {
      const integrated = embedded && row.code === code;
      const section = el(integrated ? "div" : "section", undefined, integrated ? "population-evaluation-result" : "classification-criterion-sheet");
      section.dataset.populationCriterion = row.code;
      const check = data.evaluability?.[row.code];
      const label = check?.status === "NOT_APPLICABLE" ? "Non applicabile" : check?.status === "REVIEW" ? "Da verificare" : labels[row.status] || row.status;
      if (integrated) section.setAttribute("aria-label", `${row.code} · ${label}`);
      const resultHeading = el("strong", `${row.code} · ${label}${row.strength ? ` · ${row.strength}` : ""}`);
      if (check?.blocking_reason && !integrated) {
        const icon = el("span", "⛔", "metric-blocking-icon");
        icon.dataset.populationBlocker = row.code;
        icon.setAttribute("role", "img");
        icon.setAttribute("aria-label", `PM2 bloccato: ${check.blocking_reason}`);
        icon.title = check.blocking_reason;
        resultHeading.append(icon);
      }
      const warningMessages = [...new Set(row.warnings || [])].map(warningText);
      if (warningMessages.length && !integrated) {
        const icon = el("span", "⚠", "metric-warning-icon");
        icon.dataset.populationWarning = row.code;
        icon.setAttribute("role", "img");
        icon.setAttribute("aria-label", `Avvisi ${row.code}: ${warningMessages.join("; ")}`);
        icon.title = warningMessages.join("\n");
        resultHeading.append(icon);
      }
      if (!integrated) section.append(resultHeading);
      const metric = row.metric === "AF_UPPER95" ? "AF · limite superiore 95%" : row.metric === "AF_GLOBAL" ? "AF totale"
        : row.metric === "AF_COMPONENT_PROXY" ? "AF indiretta · minimo delle componenti" : row.metric;
      const facts = [row.dataset && datasetLabel(row.dataset), row.population && row.population !== "total" && row.population.toUpperCase(),
        row.ac != null && row.an != null && `AC/AN ${row.ac}/${row.an}`].filter(Boolean).join(" · ");
      const comparison = row.metric && row.threshold != null
        ? `${metric}${row.faf_source === "RECONSTRUCTED" ? " ricalcolata" : ""}: ${display(row.value)} · soglia ${row.operator || ""} ${row.threshold}` : "";
      const measurements = row.route === "COVERED_ABSENCE"
        ? (row.status === "MET" ? [
          row.calculation?.component_inference ? "Assenza inferita" : "Assenza verificata",
          Object.keys(row.calculation?.datasets || {}).map(datasetLabel).join(" e "),
          row.calculation?.comparison_af === 0 && "AF=0 per PM2",
          ["LOCAL_COVERED_ABSENCE", "LOCAL_COMBINED_SEX"].includes(row.calculation?.policy_basis) && "Regola locale HELPER",
        ].filter(Boolean).join(" · ") : "")
        : [comparison, facts, row.calculation?.fallback_from === "sex_specific" && "Conteggi complessivi XX + XY · Regola locale HELPER"].filter(Boolean).join(" · ");
      if (measurements) section.append(el("p", measurements, "detail-note"));
      if (check) section.append(renderEvaluability(check));
      const calculationDetails = disclosure("Dettagli del calcolo"); calculationDetails.dataset.populationCalculation = row.code;
      const reason = (row.reason || "").split("; avviso: ")[0];
      const blocked = ["NOT_EVALUABLE", "EXCLUDED"].includes(row.status);
      if (reason && (!check || check.steps.find(step => step.id === check.blocked_at)?.text !== reason)) {
        (blocked && !check ? section : calculationDetails).append(el("p", reason, "detail-note"));
      }
      if (row.faf_source === "RECONSTRUCTED") {
        const calculation = row.faf_calculation;
        if (calculation?.lower !== undefined) {
          calculationDetails.append(el("p", `FAF95 ricalcolata dai conteggi AC/AN ${datasetLabel(row.dataset)} · metodo Poisson al 95%.`, "detail-note"));
          calculationDetails.append(el("p", `Intervallo di ricostruzione FAF95: ${display(calculation.lower)} – ${display(calculation.upper)}.`, "detail-note"));
        } else {
          calculationDetails.append(el("p", "FAF95: ricostruzione non completata.", "detail-note"));
        }
      }
      if (row.calculation) {
        const calculation = row.calculation;
        const failedCondition = calculation.failed_condition;
        if (failedCondition) section.append(el("p", `${failedCondition.name === "maximum_population_ac" ? "AC massimo per popolazione" : failedCondition.name}: ${display(failedCondition.value)} in ${failedCondition.population} (massimo ${display(failedCondition.threshold)}; AN ${display(failedCondition.an)}).`, "detail-note"));
        const numerical = calculation.frequency_before_quality;
        if (numerical && numerical.status !== row.status) calculationDetails.append(el("p", `Soglia numerica: ${labels[numerical.status] || numerical.status} · ${numerical.metric} ${display(numerical.value)} ${numerical.operator || ""} ${display(numerical.threshold)} · ${datasetLabel(numerical.dataset)}.`, "detail-note"));
        const explanation = calculation.method === "QUALIFIED_ABSENCE_AND_REGIONAL_COVERAGE"
          ? (calculation.component_inference ? "Assenza inferita dalle componenti con copertura regionale verificata." : "Assenza dell'allele e copertura regionale verificate.")
          : calculation.method === "PAIRED_EXACT_LOOKUPS_AND_REGIONAL_COVERAGE"
          ? "Assenza e copertura regionale verificate nei due dataset storici."
          : calculation.method === "MNV_LOWEST_COMPONENT_AF"
          ? `AF minima delle componenti per dataset. Sono confrontabili se la massima è al più ${calculation.max_af_ratio} volte la minima.`
          : calculation.method === "HIGHEST_DATASET_TOTAL_AF"
          ? "PM2 locale: massima AF totale tra dataset valutabili."
          : calculation.direction === "LOWER"
          ? `Limite inferiore binomiale esatto · ${calculation.confidence_label || `confidenza unilaterale ${calculation.confidence * 100}%`}.`
          : calculation.comparison_metric === "AF" ? "AF osservata: conteggio sotto il minimo per il limite superiore."
          : `Intervallo binomiale esatto ${calculation.confidence_label || "unilaterale al 95%"} · massima AF osservata ${display(calculation.observed_af)}.`;
        if (calculation.method) calculationDetails.append(el("p", explanation, "detail-note"));
        for (const [name, proxy] of Object.entries(calculation.component_frequencies || {})) {
          const details = proxy.components.map(({allele, af}) => `chr${allele.chromosome}:${allele.position} ${allele.reference}>${allele.alternate} · AF ${display(af)}`);
          calculationDetails.append(el("p", `${datasetLabel(name)} · ${details.join(" | ")}`, "detail-note"));
        }
        if (calculation.method === "QUALIFIED_ABSENCE_AND_REGIONAL_COVERAGE") {
          for (const [name, coverage] of Object.entries(calculation.datasets || {})) calculationDetails.append(el("p", `${datasetLabel(name)} · copertura minima ${display(coverage.mean_min)}× · ${(coverage.over_20_min * 100).toFixed(1)}% a 20× · ${coverage.positions_evaluated} basi · v${coverage.coverage_release}`, "detail-note"));
          calculationDetails.append(el("p", `Normalizzazione: ${calculation.normalization?.method === "NCBI_CONTEXTUAL_VCF" ? "indel normalizzata da NCBI" : calculation.normalization?.method === "REFERENCE_NORMALIZED" ? "riferimento locale" : "SNV"}`, "detail-note"));
        }
        const route = calculation.count_route?.matched;
        if (route) calculationDetails.append(el("p", `Via AC/AN: ≤${route.maximum_ac} alleli in ≥${route.minimum_an}, osservati in una sola popolazione.`, "detail-note"));
        if (Object.keys(calculation.excluded_observations || {}).length) {
          calculationDetails.append(el("p", `Popolazioni escluse: ${Object.entries(calculation.excluded_observations).map(([name, count]) => `${name}: ${count}`).join("; ")}.`, "detail-note"));
        }
      }
      if (row.source_results) calculationDetails.append(el("p", row.source_results.map(result => `${datasetLabel(result.dataset)}: ${labels[result.status] || result.status}`).join(" · "), "detail-note"));
      if (integrated) renderFrequencyChart(section, data, code);
      if (calculationDetails.childElementCount > 1) section.append(calculationDetails);
      if (warningMessages.length) {
        const warnings = disclosure(`Avvisi (${warningMessages.length})`); warnings.classList.add("classification-warnings");
        const warningIcon = el("span", "⚠", "metric-warning-icon"); warningIcon.setAttribute("aria-hidden", "true");
        warnings.firstElementChild.prepend(warningIcon);
        for (const warning of warningMessages) warnings.append(el("p", warning, "detail-note"));
        section.append(warnings);
      }
      (row.code === code ? content : otherCriteria).append(section);
    }
    if (otherCriteria.childElementCount > 1) content.append(otherCriteria);
    if (!embedded) renderFrequencyChart(content, data, code);
    const details = disclosure("Dati e fonti");
    const rowWarnings = new Set(data.results.flatMap(row => row.warnings || []));
    for (const warning of new Set(data.warnings || [])) if (!rowWarnings.has(warning)) details.append(el("p", warning, "classification-warnings detail-note"));
    const source = data.source_summary;
    if (source) {
      const sourceLabels = {AVAILABLE: "Dati acquisiti", NOT_QUERIED: "Dati da acquisire", ERROR: "Errore di acquisizione", UNSUPPORTED: "Allele o proiezione non supportati"};
      details.append(el("p", `gnomAD · ${sourceLabels[source.status] || source.status}`, "detail-note"));
      const allele = source.allele;
      if (allele?.assembly && allele.position) details.append(el("p", `Allele interrogato: ${allele.assembly} · chr${allele.chromosome}:${allele.position} ${allele.reference}>${allele.alternate}`, "detail-note"));
      const projection = source.scope_projection;
      if (projection?.status === "VERIFIED") {
        const original = projection.source, target = projection.target;
        details.append(el("p", `Proiezione verificata: ${original.assembly} chr${original.chromosome}:${original.position} ${original.reference}>${original.alternate} → ${target.assembly} chr${target.chromosome}:${target.position} ${target.reference}>${target.alternate}`, "detail-note"));
      }
      if (source.retrieval_status === "NOT_FOUND") details.append(el("p", "Record assente · AF e AC/AN non disponibili.", "detail-note"));
      const region = source.region_coverage;
      if (region?.datasets) {
        const depths = Object.entries(region.datasets).map(([name, row]) => `${datasetLabel(name)}: ${display(row.mean)}× · ${row.adequate ? "adeguata" : "adeguatezza non confermata"}`);
        details.append(el("p", `Copertura regionale · ${depths.join(" · ")}`, "detail-note"));
      }
    }
    const dataset = data.dataset || "joint";
    const evidence = data.evidence_summary || data.evidence || {};
    for (const [name, joint] of Object.entries(data.historical_sources ? evidence : {[dataset]: evidence[dataset]})) {
      if (!joint) continue;
      const presence = {PRESENT: "Variante osservata", NOT_OBSERVED: "Variante non osservata"}[joint.presence] || "Presenza non documentata";
      const quality = joint.filters === null || joint.filters === undefined ? "filtri non disponibili"
        : joint.filters.length ? `filtri ${joint.filters.join(", ")}` : "PASS";
      details.append(el("p", `${datasetLabel(name)} · ${presence} · ${quality}${joint.flags?.length ? ` · flag ${joint.flags.join(", ")}` : ""}`, "detail-note"));
      details.append(el("p", `${datasetLabel(name)} · AF ${display(joint.af)} · AC/AN ${display(joint.ac)}/${display(joint.an)} · omozigoti ${display(joint.ac_hom)} · emizigoti ${display(joint.ac_hemi)}`, "detail-note"));
      details.append(el("p", `FAF95 ${display(joint.grpmax_faf95)} · popolazione ${joint.grpmax_faf95_population || "—"}`, "detail-note"));
      const coverage = joint.coverage;
      if (coverage?.available) {
        if (coverage.method === "ALL_COMPONENTS") {
          const depths = ["exomes", "genomes"].map(name => {
            const component = coverage.components?.[name];
            return `${name === "exomes" ? "Exome" : "Genome"}: ${display(component?.mean)}× (copertura v${component?.coverage_release || "—"})`;
          });
          details.append(el("p", `Copertura del sito · ${depths.join(" · ")}`, "detail-note"));
        } else {
          details.append(el("p", `Copertura ${coverage.scope === "gene" ? "del gene" : coverage.scope === "region" ? "regionale" : "del sito"}: ${display(coverage.mean)}×${coverage.subset === "all" ? " · cohort totale; applicabilità al subset da verificare" : ""}`, "detail-note"));
        }
      }
    }
    if (profile) {
      if (profile.source) details.append(el("p", `Fonte soglie: ${profile.source}`, "detail-note"));
      if (profile.parameters?.applicability) {
        details.append(el("p", "Applicabilità: prevalenza, penetranza e contributo allelico della specifica.", "detail-note"));
      }
    }
    const sources = new Map((data.policy_coverage?.sources || []).map(item => [item.source, item]));
    for (const item of sources.values()) {
      if (!/^https:\/\//i.test(item.source)) continue;
      const link = el("a", `CSpec ${item.id} · versione ${item.version}${item.released ? "" : " · versione non rilasciata"}`);
      link.href = item.source; link.target = "_blank"; link.rel = "noopener noreferrer";
      const paragraph = el("p"); paragraph.append(link); details.append(paragraph);
    }
    for (const [title, url] of [["Apri gnomAD", data.source_url], ["Indicazioni ClinGen sulle frequenze", data.guidance_url]]) {
      if (!url || !/^https?:\/\//i.test(url)) continue;
      const link = el("a", title); link.href = url; link.target = "_blank"; link.rel = "noopener noreferrer";
      const paragraph = el("p"); paragraph.append(link); details.append(paragraph);
    }
    content.append(details);
    const founder = data.founder_settings;
    if (founder) {
      const form = el("form", undefined, "classification-criterion-sheet");
      form.dataset.populationFounderForm = code;
      form.append(el("p", founder.description, "detail-note"));
      const fields = el("div", undefined, "classification-criterion-fields");
      const stateLabel = el("label", "Esito della verifica"), state = el("select");
      state.dataset.populationFounderState = code;
      for (const [value, title] of founder.choices) {
        const option = el("option", title); option.value = value; state.append(option);
      }
      state.value = founder.state; stateLabel.append(state); fields.append(stateLabel);
      const referenceLabel = el("label", "Fonte consultata"), reference = el("input"); reference.type = "text"; reference.maxLength = 2000;
      reference.value = founder.review?.reference || ""; reference.dataset.populationFounderReference = code;
      referenceLabel.append(reference); fields.append(referenceLabel);
      const noteLabel = el("label", "Motivazione della verifica"), note = el("textarea"); note.maxLength = 2000;
      note.value = founder.review?.note || ""; note.dataset.populationFounderNote = code;
      noteLabel.append(note); fields.append(noteLabel);
      const buttons = el("div", undefined, "classification-actions");
      const save = el("button", "Salva verifica e ricalcola", "primary"); save.type = "submit"; save.dataset.populationFounderSave = code;
      const reread = el("button", "Rileggi verifica"); reread.type = "button"; reread.hidden = true;
      reread.addEventListener("click", () => load(false));
      const message = el("p", founder.review ? "Verifica salvata per questo allele e contesto." : "Verifica per questo allele e contesto da documentare.", "detail-note");
      message.setAttribute("role", "status");
      for (const input of [state, reference, note]) input.addEventListener("input", () => {
        reference.required = note.required = state.value !== "UNKNOWN";
        apply.disabled = true; message.textContent = "Verifica modificata: salva per ricalcolare gli esiti.";
      });
      reference.required = note.required = state.value !== "UNKNOWN";
      form.addEventListener("submit", async event => {
        event.preventDefault(); if (!form.reportValidity()) return;
        controller?.abort(); controller = new AbortController(); const pending = controller;
        current = null; apply.disabled = true; refresh.disabled = true;
        for (const input of [state, reference, note, save]) input.disabled = true;
        message.textContent = "Salvataggio verifica e ricalcolo…";
        try {
          const updated = await call("population/founder/save", {...selection, state: state.value,
            review_reference: reference.value, review_note: note.value, expected_revision: founder.revision,
            profile_digest: founder.profile_digest, include_evidence: false}, pending.signal);
          if (closed || pending.signal.aborted) return;
          current = updated; render(updated);
          thresholdChanges.dispatchEvent(new CustomEvent("changed", {detail: {reviewKey: founder.key, source: container}}));
        } catch (error) {
          if (!closed && !pending.signal.aborted) {
            message.textContent = error.message; reread.hidden = false;
            for (const input of [state, reference, note, save]) input.disabled = false;
          }
        } finally { if (!closed && !pending.signal.aborted) refresh.disabled = false; }
      });
      buttons.append(save, reread); form.append(fields, buttons, message);
      const review = disclosure(founder.title);
      review.open = data.results.some(row => row.code === code && row.status === "NOT_EVALUABLE")
        && !!(profile?.criteria?.[code]?.requires_founder_exclusion || profile?.criteria?.[code]?.requires_source_review);
      review.append(form); content.append(review);
    }
    const settings = data.threshold_settings;
    if (settings?.enabled && ["BS1", "PM2"].includes(code)) {
      const form = el("form", undefined, "classification-criterion-sheet");
      form.dataset.populationThresholdForm = code;
      form.append(el("p", `${settings.gene} · ${settings.disease} · ${settings.inheritance}`, "detail-note"));
      form.append(el("p", "Le soglie salvate valgono per tutte le varianti di questo gene–fenotipo ed ereditarietà.", "detail-note"));
      if (settings.unavailable_codes?.length) {
        form.append(el("p", `Il salvataggio abilita ${settings.unavailable_codes.join(" / ")} come regola locale usando la metrica indicata nei campi.`, "detail-note"));
      }
      const fields = el("div", undefined, "classification-criterion-fields"), inputs = new Map();
      for (const criterion of ["BS1", "PM2"]) {
        const rule = settings.criteria[criterion];
        const count = ["AC", "GENOTYPES"].includes(rule.metric);
        const label = el("label", `${criterion} · ${rule.metric} ${rule.operator}${count ? " (conteggio)" : ""}`);
        const input = el("input"); input.type = "number"; input.step = count ? "1" : "any"; input.min = "0"; if (!count) input.max = "1"; input.required = true;
        input.value = String(rule.threshold); input.dataset.populationThreshold = criterion;
        if (rule.paired_absence_sources) {
          input.readOnly = true;
          label.append(el("small", "Assenza in entrambi i dataset; soglia vincolata.", "detail-note"));
        }
        input.setAttribute("aria-label", `Soglia ${criterion} per gene–fenotipo`);
        const percent = el("small", undefined, "detail-note");
        const updatePercent = () => { percent.textContent = input.value && Number.isFinite(Number(input.value)) ? count ? `${Number(input.value)} alleli` : `${Number(input.value) * 100}%` : ""; };
        input.addEventListener("input", updatePercent); updatePercent();
        label.append(input, percent); fields.append(label); inputs.set(criterion, input);
      }
      const buttons = el("div", undefined, "classification-actions");
      const save = el("button", "Salva soglie per gene–fenotipo", "primary"); save.type = "submit"; save.dataset.populationThresholdSave = code;
      const reset = el("button", "Ripristina profilo iniziale"); reset.type = "button"; reset.disabled = !settings.has_override; reset.dataset.populationThresholdReset = code;
      const reread = el("button", "Rileggi soglie"); reread.type = "button"; reread.hidden = true;
      reread.addEventListener("click", () => load(false));
      const message = el("p", settings.has_override ? "Soglie personalizzate salvate." : "", "detail-note"); message.setAttribute("role", "status");
      inputs.forEach(input => input.addEventListener("input", () => {
        apply.disabled = true;
        message.textContent = "Soglie modificate: salva per ricalcolare gli esiti con questi valori.";
      }));
      const edit = async resetToInitial => {
        if (!resetToInitial && !form.reportValidity()) return;
        controller?.abort(); controller = new AbortController(); const pending = controller;
        current = null; apply.disabled = true; refresh.disabled = true;
        save.disabled = true; reset.disabled = true; inputs.forEach(input => { input.disabled = true; });
        message.textContent = "Salvataggio soglie e ricalcolo…";
        try {
          const updated = await call(`population/thresholds/${resetToInitial ? "reset" : "save"}`, {...selection,
            thresholds: Object.fromEntries([...inputs].map(([key, input]) => [key, Number(input.value)])),
            expected_revision: settings.revision, profile_digest: settings.profile_digest, include_evidence: false}, pending.signal);
          if (closed || pending.signal.aborted) return;
          current = updated; render(updated);
          thresholdChanges.dispatchEvent(new CustomEvent("changed", {detail: {contextKey, source: container}}));
        } catch (error) {
          if (!closed && !pending.signal.aborted) {
            message.textContent = error.message; reread.hidden = false;
            save.disabled = false; reset.disabled = !settings.has_override; inputs.forEach(input => { input.disabled = false; });
          }
        } finally { if (!closed && !pending.signal.aborted) refresh.disabled = false; }
      };
      form.addEventListener("submit", event => { event.preventDefault(); edit(false); });
      reset.addEventListener("click", () => edit(true));
      buttons.append(save, reset, reread); form.append(fields, buttons, message);
      const thresholds = disclosure("Modifica soglie gene–fenotipo"); thresholds.dataset.populationThresholdEditor = "";
      thresholds.append(form); content.append(thresholds);
    } else if (settings?.enabled === false && ["BS1", "PM2"].includes(code) && settings.reason) {
      details.append(el("p", settings.reason, "detail-note"));
    }
    apply.disabled = data.requires_review || !data.criteria.length;
    apply.textContent = data.criteria.length ? `Usa ${data.criteria.map(row => row.code).join(" / ")} nella classificazione` : "Nessun criterio trasferibile";
    onUpdate?.(data);
  };
  const load = async fetchPopulation => {
    controller?.abort(); controller = new AbortController();
    const pending = controller;
    refresh.disabled = true; apply.disabled = true; current = null;
    status.hidden = false;
    status.textContent = fetchPopulation ? "Acquisizione gnomAD…" : "Valutazione dati disponibili…";
    try {
      const data = await call("population/evaluate", {...selection, fetch_population: fetchPopulation, include_evidence: false}, pending.signal);
      if (closed || pending.signal.aborted) return;
      current = data; render(data);
    } catch (error) {
      if (!closed && !pending.signal.aborted) status.textContent = error.message;
    } finally { if (!closed && !pending.signal.aborted) refresh.disabled = false; }
  };
  refresh.addEventListener("click", () => load(true));
  apply.addEventListener("click", () => { if (current && !apply.disabled) onApply(current); });
  const changed = event => {
    const matches = event.detail.reviewKey ? event.detail.reviewKey === current?.founder_settings?.key
      : contextKey && event.detail.contextKey === contextKey;
    if (!closed && event.detail.source !== container && matches) load(false);
  };
  thresholdChanges.addEventListener("changed", changed);
  load(false);
  return {close: () => { closed = true; controller?.abort(); thresholdChanges.removeEventListener("changed", changed); }};
}
