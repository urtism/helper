// AF source measurements and profile thresholds; never evaluates clinical criteria.
const NS = "http://www.w3.org/2000/svg";
let chartSequence = 0;
let activeHint = null;
const node = (tag, text, cls) => {
  const result = document.createElement(tag);
  if (text !== undefined) result.textContent = text;
  if (cls) result.className = cls;
  return result;
};
const svg = (tag, attributes = {}, text) => {
  const result = document.createElementNS(NS, tag);
  for (const [key, value] of Object.entries(attributes)) result.setAttribute(key, value);
  if (text !== undefined) result.textContent = text;
  return result;
};
const numeric = value => typeof value === "number" && Number.isFinite(value);
const frequency = value => numeric(value) ? `${(value * 100).toLocaleString("it-IT", {maximumSignificantDigits: 4})}%` : "non disponibile";
const decimal = value => numeric(value) ? value.toLocaleString("it-IT", Number.isInteger(value)
  ? {maximumFractionDigits: 0} : {maximumSignificantDigits: 5}) : "—";
const colors = {PM2: "#c42d39", BA1: "#18743c", BS1: "#429256"};
const pointColors = {...colors, BS1: "#86c96d", NEUTRAL: "#286ca6"};

function pointBand(value, thresholds) {
  // Visual comparison of observed AF with the plotted thresholds. Clinical
  // metrics, quality and other VCEP conditions remain in the evaluator.
  for (const code of ["BA1", "BS1", "PM2"]) {
    const threshold = thresholds.find(item => item.code === code && item.plottable && numeric(item.value));
    if (!threshold) continue;
    const matches = {"<": value < threshold.value, "<=": value <= threshold.value,
      ">": value > threshold.value, ">=": value >= threshold.value}[threshold.operator];
    if (matches) return code;
  }
  return "NEUTRAL";
}

function qualityHint(quality, label, hints) {
  const wrapper = node("span", undefined, "af-quality-hint");
  const state = quality?.status || "BLOCKED";
  const status = {BLOCKED: "Non valutabile", WARNING: "Valutabile con avvisi"}[state];
  const button = node("button", undefined, `af-quality-icon af-quality-${state.toLowerCase()}`);
  button.type = "button";
  button.dataset.afQuality = state;
  button.setAttribute("aria-label", `${label}: ${status}`);
  const icon = svg("svg", {viewBox: "0 0 24 24", "aria-hidden": "true", width: 20, height: 20});
  if (state === "BLOCKED") icon.append(svg("path", {d: "M6 6L18 18M18 6L6 18", fill: "none", stroke: "#c42d39", "stroke-width": 3, "stroke-linecap": "round"}));
  else if (state === "WARNING") {
    icon.append(svg("path", {d: "M12 2L23 22H1Z", fill: "#f3c64b", stroke: "#977012", "stroke-width": 1}));
    icon.append(svg("path", {d: "M12 8V14M12 17V18", fill: "none", stroke: "#513b08", "stroke-width": 2, "stroke-linecap": "round"}));
  }
  button.append(icon);
  wrapper.append(button);
  hints.bind(button, `${label} · ${status} · ${quality?.reason || "Informazioni di qualità non disponibili"}`);
  return wrapper;
}

function chartHints(canvas, scroll, id) {
  const tooltip = node("span", undefined, "af-quality-tooltip");
  tooltip.id = id;
  tooltip.setAttribute("role", "tooltip");
  canvas.append(tooltip);
  let anchor = null, pinned = false;
  const focused = target => target?.getRootNode().activeElement === target;
  const hide = () => {
    delete tooltip.dataset.open;
    anchor = null; pinned = false;
    document.removeEventListener("pointerdown", outside, true);
    document.removeEventListener("keydown", escape, true);
    if (activeHint?.hide === hide) activeHint = null;
  };
  const outside = event => {
    const path = event.composedPath();
    if (!path.includes(anchor) && !path.includes(tooltip)) hide();
  };
  const escape = event => {
    if (event.key !== "Escape") return;
    const focused = anchor;
    event.preventDefault(); event.stopPropagation(); hide(); focused?.blur();
  };
  const show = (target, text, pin = false) => {
    if (activeHint?.hide !== hide) activeHint?.hide();
    pinned = pin || (target === anchor && pinned);
    anchor = target; activeHint = {hide};
    tooltip.textContent = text; tooltip.dataset.open = "true";
    const frame = scroll.getBoundingClientRect(), bounds = target.getBoundingClientRect();
    tooltip.style.width = `${Math.min(220, Math.max(0, frame.width - 12))}px`;
    const above = Math.max(0, bounds.top - frame.top - 12);
    const below = Math.max(0, frame.bottom - bounds.bottom - 12);
    tooltip.style.maxHeight = `${Math.min(180, Math.max(above, below))}px`;
    const size = tooltip.getBoundingClientRect(), origin = canvas.getBoundingClientRect();
    const left = Math.max(frame.left + 6, Math.min(bounds.left + bounds.width / 2 - size.width / 2, frame.right - size.width - 6));
    const preferredTop = bounds.top - size.height - 6 >= frame.top + 6 ? bounds.top - size.height - 6 : bounds.bottom + 6;
    const top = Math.max(frame.top + 6, Math.min(preferredTop, frame.bottom - size.height - 6));
    tooltip.style.left = `${left + size.width / 2 - origin.left}px`;
    tooltip.style.top = `${top - origin.top}px`;
    document.addEventListener("pointerdown", outside, true);
    document.addEventListener("keydown", escape, true);
  };
  scroll.addEventListener("scroll", () => {
    if (anchor && (pinned || focused(anchor))) show(anchor, tooltip.textContent, pinned);
    else hide();
  }, {passive: true});
  tooltip.addEventListener("pointerleave", () => {
    if (!pinned && !focused(anchor)) hide();
  });
  return {bind(target, text) {
    target.setAttribute("aria-describedby", id);
    target.addEventListener("pointerenter", () => show(target, text));
    target.addEventListener("pointerleave", event => {
      if (anchor === target && !pinned && !focused(target) && !tooltip.contains(event.relatedTarget)) hide();
    });
    target.addEventListener("focus", () => show(target, text));
    target.addEventListener("blur", () => { if (anchor === target) hide(); });
    target.addEventListener("click", () => {
      if (anchor === target && pinned) hide();
      else show(target, text, true);
    });
    if (target.namespaceURI === NS) target.addEventListener("keydown", event => {
      if (event.key === "Enter" || event.key === " ") { event.preventDefault(); show(target, text, true); }
    });
  }};
}

function populationHint(population, source, point, hints) {
  const wrapper = node("span", undefined, "af-quality-hint");
  const button = node("button", population.label, "af-population-name");
  button.type = "button";
  button.dataset.afPopulationLabel = population.id;
  const fullName = population.full_label || population.label;
  button.setAttribute("aria-label", `${fullName} · ${source.label}`);
  wrapper.append(button);
  hints.bind(button, `${fullName} · ${source.label}: AF ${frequency(point.af)}; AC/AN ${decimal(point.ac)}/${decimal(point.an)}`);
  return wrapper;
}

export function renderFrequencyChart(container, data, code) {
  const chart = data.frequency_chart;
  if (!chart?.datasets?.length || !chart.populations?.length) return;
  const chartId = `acmg-af-${++chartSequence}`;
  const section = node("section", undefined, "acmg-af-chart");
  section.dataset.afChart = code;
  section.dataset.tooltipManaged = "local";
  const header = node("div", undefined, "af-chart-heading");
  const heading = node("div");
  heading.append(node("strong", "Frequenza allelica"));
  header.append(heading); section.append(header);
  const legend = node("div", undefined, "af-chart-legend");
  for (const threshold of chart.thresholds || []) {
    const item = node("span", undefined, "af-threshold-key");
    item.dataset.afThresholdKey = threshold.code;
    item.style.setProperty("--af-threshold-color", colors[threshold.code]);
    const mark = node("span", "", "af-threshold-swatch"); mark.setAttribute("aria-hidden", "true");
    if (threshold.code === "BS1") mark.classList.add("af-threshold-dashed");
    const value = threshold.plottable ? `${threshold.value} (${frequency(threshold.value)})` : decimal(threshold.value);
    const metric = {AF_GLOBAL: "AF totale", AF_UPPER95: "AF sup. 95%", AF_LOWER_CI: "AF inf. 95%", GENOTYPES: "Genotipi"}[threshold.metric] || threshold.metric;
    const upper = numeric(threshold.maximum_value) ? ` e ${threshold.maximum_operator} ${threshold.maximum_value}` : "";
    const text = threshold.metric === "COVERED_ABSENCE"
      ? `${threshold.code} · assenza verificata`
      : `${threshold.code} · ${metric} ${threshold.operator} ${value}${upper}${threshold.count_conditions ? ` · ${threshold.count_conditions}` : ""}`;
    item.append(mark, node("span", text));
    const pinned = Object.entries(threshold.dataset_by_release || {});
    if (pinned.length) item.setAttribute("aria-label", text + " · Dataset: " + pinned.map(([release, dataset]) => `${release}: ${dataset}`).join("; "));
    legend.append(item);
  }
  if (!chart.thresholds?.length) legend.append(node("span", "Soglie non disponibili per il contesto selezionato", "detail-note"));
  section.append(legend);
  const scroll = node("div", undefined, "af-chart-scroll");
  const canvas = node("div", undefined, "af-chart-canvas");
  scroll.append(canvas); section.append(scroll);
  const hints = chartHints(canvas, scroll, `${chartId}-tooltip`);
  const datasets = chart.datasets, populations = chart.populations;
  const left = 82, right = 18, gap = 16, top = 34, bottom = 142, zeroY = 164;
  const width = 1000;
  const plotWidth = width - left - right;
  const groupWidth = (plotWidth - (datasets.length - 1) * gap) / datasets.length;
  canvas.style.width = `${width}px`;
  const positive = [...populations.flatMap(population => datasets.map(source => population.values[source.id]?.af)),
    ...(chart.thresholds || []).filter(t => t.plottable).map(t => t.value)].filter(v => numeric(v) && v > 0 && v <= 1);
  const low = positive.length ? Math.min(-1, Math.floor(Math.log10(Math.min(...positive))) - 1) : -6;
  const high = positive.length ? Math.min(0, Math.ceil(Math.log10(Math.max(...positive)))) : 0;
  const y = value => value === 0 ? zeroY : bottom - (Math.log10(value) - low) / (high - low) * (bottom - top);
  const graph = svg("svg", {viewBox: `0 0 ${width} 180`, role: "group",
    "aria-label": `AF delle popolazioni affiancate per ${datasets.map(s => s.label).join(", ")}`,
    "aria-describedby": `${chartId}-description`});
  graph.append(svg("desc", {id: `${chartId}-description`}, "Popolazioni raggruppate per dataset sulla stessa scala logaritmica. Puntini cliccabili: rossi sotto PM2, verde chiaro sopra BS1, verde scuro sopra BA1, blu tra le soglie; i confronti rispettano gli operatori del profilo. AF zero osservata è separata sotto l’asse; AF non disponibile non viene rappresentata come zero."));
  datasets.forEach((source, index) => {
    const start = left + index * (groupWidth + gap);
    graph.append(svg("rect", {x: start, y: 22, width: groupWidth, height: 152, fill: index % 2 ? "#ffffff" : "#f3f7fb"}));
    const title = svg("text", {x: start + groupWidth / 2, y: 14, "text-anchor": "middle", class: "af-dataset-heading"}, source.label);
    graph.append(title);
  });
  const step = Math.max(1, Math.ceil((high - low) / 6));
  for (let exponent = low; exponent <= high; exponent += step) {
    const value = 10 ** exponent, height = y(value);
    graph.append(svg("line", {x1: left, x2: width - right, y1: height, y2: height, stroke: "#dce4ed"}),
      svg("text", {x: left - 9, y: height + 4, "text-anchor": "end", class: "af-axis-label"}, frequency(value)));
  }
  graph.append(svg("line", {x1: left, x2: width - right, y1: zeroY, y2: zeroY, stroke: "#dce4ed", "stroke-dasharray": "2 4"}),
    svg("text", {x: left - 9, y: zeroY + 4, "text-anchor": "end", class: "af-axis-label"}, "0 osservato"));
  datasets.slice(1).forEach((source, index) => {
    const x = left + (index + 1) * (groupWidth + gap) - gap / 2;
    graph.append(svg("line", {x1: x, x2: x, y1: 4, y2: 174, stroke: "#d4dde7", "stroke-width": 1, "aria-hidden": "true"}));
  });
  for (const threshold of chart.thresholds || []) {
    if (!threshold.plottable || !numeric(threshold.value) || threshold.value < 0 || threshold.value > 1) continue;
    const height = y(threshold.value);
    datasets.forEach((source, index) => {
      const start = left + index * (groupWidth + gap);
      graph.append(svg("line", {x1: start, x2: start + groupWidth, y1: height, y2: height,
        stroke: colors[threshold.code], "stroke-width": 1.8, "stroke-dasharray": threshold.code === "BS1" ? "6 4" : "none",
        "data-af-threshold": threshold.code, "data-af-threshold-value": threshold.value, "data-af-threshold-dataset": source.id}));
    });
  }
  const cells = node("div", undefined, "af-dataset-cells");
  cells.style.gridTemplateColumns = `repeat(${datasets.length}, ${groupWidth}px)`;
  cells.style.columnGap = `${gap}px`;
  cells.style.marginLeft = `${left}px`;
  cells.style.marginRight = `${right}px`;
  datasets.forEach((source, datasetIndex) => {
    const start = left + datasetIndex * (groupWidth + gap);
    const cell = node("div", undefined, "af-dataset-populations"); cell.dataset.afDataset = source.id;
    cell.style.gridTemplateColumns = `repeat(${populations.length}, minmax(0, 1fr))`;
    const anyKnown = populations.some(population => numeric(population.values[source.id]?.af));
    if (!anyKnown) {
      const sourceAvailable = !data.source_summary?.status || data.source_summary.status === "AVAILABLE";
      const message = !sourceAvailable ? "Dati non disponibili"
        : source.presence === "NOT_OBSERVED" ? "Variante not found" : "AF non disponibile";
      graph.append(svg("text", {x: start + groupWidth / 2, y: 90, "text-anchor": "middle", class: "af-missing-label", "data-af-missing": source.id}, message));
    }
    populations.forEach((population, populationIndex) => {
      const point = population.values[source.id] || {}, x = start + groupWidth * (populationIndex + .5) / populations.length;
      const known = numeric(point.af) && point.af >= 0 && point.af <= 1;
      const description = `${population.full_label || population.label} · ${source.label}: AF ${frequency(point.af)}; AC/AN ${decimal(point.ac)}/${decimal(point.an)}`;
      if (known) {
        const band = pointBand(point.af, chart.thresholds || []);
        const circle = svg("circle", {cx: x, cy: y(point.af), r: population.id === "total" ? 4 : 3.3,
          fill: pointColors[band], stroke: "white", "stroke-width": 1.2, "data-af-band": band,
          "data-af-point": source.id, "data-af-population": population.id, "data-af-value": point.af,
          role: "button", tabindex: 0, "aria-label": description});
        hints.bind(circle, `${description} · ${band === "NEUTRAL" ? "AF tra le soglie disponibili" : `Confronto grafico AF: fascia ${band}`}`);
        graph.append(circle);
        if (populations.length <= 2) graph.append(svg("text", {x, y: Math.max(28, y(point.af) - 9), "text-anchor": "middle", class: "af-point-label"}, frequency(point.af)));
      } else if (anyKnown) {
        const missing = svg("text", {x, y: 90, "text-anchor": "middle", class: "af-missing-label",
          "data-af-missing-population": population.id}, "—");
        graph.append(missing);
      }
      const column = node("div", undefined, "af-population-cell"); column.dataset.afPopulation = population.id;
      column.append(populationHint(population, source, point, hints));
      const quality = point.quality?.[code] || source.quality?.[code];
      const hasData = population.id === "total" || known || !!point.quality?.[code];
      if (hasData && quality?.status !== "PASS") column.append(qualityHint(quality, `${source.label} · ${population.label} · ${code}`, hints));
      cell.append(column);
    });
    cells.append(cell);
  });
  canvas.append(graph, cells);
  const help = node("details", undefined, "af-chart-help");
  help.append(node("summary", "Legenda"),
    node("p", "Puntini: rosso PM2 · verde chiaro BS1 · verde scuro BA1 · blu tra le soglie. AF osservata su scala logaritmica; FAF95 e limiti di confidenza sono metriche diverse.", "af-chart-caption"),
    node("p", "△ Avvisi · ✕ Non valutabile. Clic per i dettagli; Esc per chiudere.", "af-chart-caption"));
  section.append(help);
  container.append(section);
}
