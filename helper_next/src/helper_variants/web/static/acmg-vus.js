export function vusScoreTier(classification, points) {
  if (classification !== "VUS" || !Number.isInteger(points) || points < 0 || points > 5) return null;
  return points >= 4 ? "high" : points >= 2 ? "mid" : "low";
}
