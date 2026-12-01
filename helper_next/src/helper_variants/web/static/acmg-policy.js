// Policy provenance only: a VCEP profile covers the listed criteria.
export function renderPopulationPolicy(container, policy) {
  container.replaceChildren();
  delete container.dataset.populationVcep;
  container.classList.add("classification-vcep");
  container.hidden = policy?.policy_type !== "VCEP";
  if (container.hidden) return;
  container.dataset.populationVcep = policy.cspec_id || policy.id;
  const svgNS = "http://www.w3.org/2000/svg";
  const icon = document.createElementNS(svgNS, "svg");
  icon.setAttribute("viewBox", "0 0 24 24"); icon.setAttribute("width", "22"); icon.setAttribute("height", "22");
  icon.setAttribute("aria-hidden", "true"); icon.setAttribute("focusable", "false");
  icon.setAttribute("fill", "none"); icon.setAttribute("stroke", "currentColor"); icon.setAttribute("stroke-width", "1.6");
  for (const [cx, cy, r] of [[12, 6, 3], [4.5, 9, 2], [19.5, 9, 2]]) {
    const circle = document.createElementNS(svgNS, "circle");
    circle.setAttribute("cx", cx); circle.setAttribute("cy", cy); circle.setAttribute("r", r); icon.append(circle);
  }
  const people = document.createElementNS(svgNS, "path");
  people.setAttribute("d", "M6 21v-4a6 6 0 0 1 12 0v4M1 19v-3a3.5 3.5 0 0 1 4-3.5M23 19v-3a3.5 3.5 0 0 0-4-3.5");
  icon.append(people);
  const text = document.createElement("div");
  const link = document.createElement(/^https:\/\//i.test(policy.source || "") ? "a" : "strong");
  const name = policy.panel_name === "VCEP" ? "VCEP" : `VCEP · ${policy.panel_name || policy.label || policy.id}`;
  link.textContent = `${name}${policy.cspec_id ? ` · ${policy.cspec_id}` : ""} · v${policy.version}`;
  if (link.tagName === "A") { link.href = policy.source; link.target = "_blank"; link.rel = "noopener noreferrer"; }
  const scope = document.createElement("small");
  scope.textContent = `${policy.label || "Profilo specifico"} · criteri di frequenza: ${(policy.criteria || []).join(", ")}`;
  text.append(link, scope); container.append(icon, text);
}
