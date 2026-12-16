"""Population evaluation over current evidence, shared across ACMG views.

Population changes must not invalidate the expensive PVS1 computation cache.
Each caller owns a bounded, request-local reader, shared across its contexts.
"""
import sqlite3
from functools import partial

from helper_next.core import acmg_classification as classification
from helper_next.core import acmg_population as population
from helper_next.core import acmg_population_preferences as preferences
from helper_next.core import acmg_population_rules as rules
from helper_next.core import acmg_population_reviews as reviews
from helper_next.core.acmg_digest import digest
from helper_next.core.acmg_sources import SourceManager


ALLELE = ("assembly", "chromosome", "position", "reference", "alternate")


class PopulationReader:
    def __init__(self, identities=(), *, results=None):
        from helper_variants import gnomad_frequency
        alleles = list(dict.fromkeys(tuple(identity[field] for field in ALLELE) for identity in identities
                                    if all(field in identity for field in ALLELE)))
        self._raw = dict(zip(alleles, gnomad_frequency.cached_variants(alleles))) if alleles else {}
        self._sources = SourceManager(population_lookup=self._lookup)
        self._packets = {}
        self._packet_revisions = {}
        self._selections = {} if alleles else None
        self._results = results

    def _lookup(self, *allele, **kwargs):
        from helper_variants import gnomad_frequency
        if allele in self._raw:
            # SourceManager qualifies this request-owned JSON without mutating
            # it. Copying every population row here dominates large table reads.
            return self._raw[allele]
        return gnomad_frequency.cached_variant(*allele, **kwargs)

    def _packet(self, identity):
        from helper_variants.gnomad_non_cancer import required_sources
        # Historical cohorts may need a full-cohort packet depending on the exact policy.
        context = (identity["gene"], identity["disease"], tuple(identity["inheritance"])) if required_sources(identity) else ()
        key = (tuple(identity[field] for field in ALLELE), context)
        if key not in self._packets:
            self._packets[key] = self._sources.population(identity, fetch=False)
        return self._packets[key]

    def evaluate(self, identity, *, fetch=False):
        # A table batch shares a policy per gene/disease/inheritance context;
        # allele exclusions and founder reviews remain allele-specific.
        key = (identity.get("gene"), identity.get("disease"), tuple(identity.get("inheritance", [])))
        if self._selections is None:
            profile, coverage = rules.select(identity), rules.coverage(identity)
        else:
            if key not in self._selections:
                self._selections[key] = (rules.select(identity), rules.coverage(identity))
            profile, coverage = self._selections[key]
        packet = self._sources.population(identity, fetch=True) if fetch else self._packet(identity)
        review = reviews.latest(identity, profile)

        def calculate():
            return population.evaluate(identity, packet, profile, policy_coverage=coverage, founder_review=review)

        if self._results is None or packet.get("status") in {"ERROR", "UNREACHABLE"}:
            return calculate()
        signature = digest([population.VERSION, self._packet_revision(packet), profile, coverage, review])["value"]
        return self._results.evaluate(rules.CODES, identity, signature, calculate)

    def view_revision(self, identity):
        """Refresh browser results on allele/policy edits, not retrieval timestamps."""
        return digest([self._packet_revision(self._packet(identity)), rules.revision(),
                       preferences.revision(), population.VERSION, classification.VERSION])["value"]

    def _packet_revision(self, packet):
        key = id(packet)
        if key not in self._packet_revisions:
            evidence = {name: packet.get(name) for name in ("source_id", "status", "reason")}
            evidence["data"] = _frequency_data(packet.get("data"))
            self._packet_revisions[key] = (packet, digest(evidence)["value"])
        return self._packet_revisions[key][1]

    def outcome(self, identity):
        """Evaluate frequencies before considering the other criteria."""
        try:
            return _population_outcome(self.evaluate(identity))
        except (KeyError, ValueError, TypeError, OSError, sqlite3.Error) as exc:
            return _population_error(exc)

    def apply(self, molecular):
        """Combine current frequencies for single-reader callers."""
        try:
            outcome = self.outcome(molecular["identity"])
            return classification.combine_automatic(molecular, [(rules.CODES, outcome)])
        except (KeyError, ValueError, TypeError, OSError, sqlite3.Error) as exc:
            return classification.combine_automatic(molecular, [(rules.CODES, _population_error(exc))])


def _frequency_data(data):
    if data is None:
        return None
    result = {key: value for key, value in data.items() if key not in {"retrieved_at", "cache"}}
    if data.get("region_coverage"):
        result["region_coverage"] = {key: value for key, value in data["region_coverage"].items() if key != "retrieved_at"}
    if data.get("cohorts"):
        result["cohorts"] = {name: {key: value for key, value in cohort.items() if key != "retrieved_at"}
                             for name, cohort in data["cohorts"].items()}
    if data.get("full_cohort"):
        full = data["full_cohort"]
        result["full_cohort"] = {**{key: full.get(key) for key in ("source_id", "status", "reason")},
                                 "data": _frequency_data(full.get("data"))}
    return result


def _population_outcome(evaluated, candidate_criteria=None):
    criteria = evaluated["criteria"]
    results = evaluated["results"]
    policy = None
    if candidate_criteria is None and criteria:
        policy = partial(_apply_population_policy, evaluated)
    elif candidate_criteria is not None:
        conflicts = population.context_conflicts(evaluated, candidate_criteria)
        if conflicts:
            criteria = [row for row in criteria if row["code"] not in conflicts]
            results = [dict(row, status="NOT_MET", reason=conflicts[row["code"]])
                       if row["code"] in conflicts else row for row in results]
    # The save endpoint archives the full evidence. Automatic views use compact outcomes.
    detail = {key: evaluated[key] for key in ("version", "evidence_id", "release", "dataset", "requires_review", "warnings")}
    detail["results"] = results
    profile = evaluated.get("profile") or {}
    coverage = evaluated.get("policy_coverage") or {}
    detail.update(profile_id=profile.get("id"), profile_label=profile.get("label"),
                  policy_type=profile.get("policy_type"), coverage_status=coverage.get("status"),
                  coverage_reason=coverage.get("reason"))
    return classification.AutomaticOutcome(criteria, {"population": detail}, evaluated["requires_review"],
                                           tuple(evaluated["warnings"]), apply_policy=policy)


def _apply_population_policy(evaluated, candidate_criteria):
    try:
        return _population_outcome(evaluated, candidate_criteria)
    except (KeyError, ValueError, TypeError, OSError, sqlite3.Error) as exc:
        return _population_error(exc)


def _population_error(exc):
    return classification.AutomaticOutcome(None, {"population": {"error": str(exc), "requires_review": True}},
                                           requires_review=True, warnings=("Frequenze non valutabili: " + str(exc),))
