"""Fresh population evidence over durable molecular results; never fetch or write.

Population changes must not invalidate the expensive PVS1 computation cache.
Each caller owns a bounded, request-local reader, shared across its contexts.
"""
import sqlite3
from functools import partial

from helper_next.core import acmg_classification as classification
from helper_next.core import acmg_population as population
from helper_next.core import acmg_population_rules as rules
from helper_next.core import acmg_population_reviews as reviews
from helper_next.core.acmg_digest import digest
from helper_next.core.acmg_sources import SourceManager


ALLELE = ("assembly", "chromosome", "position", "reference", "alternate")


class PopulationReader:
    def __init__(self, identities=()):
        from helper_variants import gnomad_frequency
        alleles = list(dict.fromkeys(tuple(identity[field] for field in ALLELE) for identity in identities))
        self._raw = dict(zip(alleles, gnomad_frequency.cached_variants(alleles))) if alleles else {}
        self._sources = SourceManager(population_lookup=self._lookup)
        self._packets = {}
        self._selections = {} if alleles else None

    def _lookup(self, *allele, **kwargs):
        from helper_variants import gnomad_frequency
        if allele in self._raw:
            # SourceManager qualifies this request-owned JSON without mutating
            # it. Copying every population row here dominates large table reads.
            return self._raw[allele]
        return gnomad_frequency.cached_variant(*allele, **kwargs)

    def _packet(self, identity):
        from helper_variants.gnomad_non_cancer import required_sources
        key = (tuple(identity[field] for field in ALLELE), required_sources(identity))
        if key not in self._packets:
            self._packets[key] = self._sources.population(identity, fetch=False)
        return self._packets[key]

    def evaluate(self, identity):
        # A table batch shares a policy per gene/disease/inheritance context;
        # allele exclusions and founder reviews remain allele-specific.
        key = (identity.get("gene"), identity.get("disease"), tuple(identity.get("inheritance", [])))
        if self._selections is None:
            profile, coverage = rules.select(identity), rules.coverage(identity)
        else:
            if key not in self._selections:
                self._selections[key] = (rules.select(identity), rules.coverage(identity))
            profile, coverage = self._selections[key]
        return population.evaluate(identity, self._packet(identity), profile, policy_coverage=coverage,
                                   founder_review=reviews.latest(identity, profile))

    def view_revision(self, identity):
        """Refresh browser results on allele/policy edits, not retrieval timestamps."""
        evidence = population.evaluate(identity, self._packet(identity), rules.select(identity))
        return digest([evidence["evidence_id"], rules.revision(), classification.VERSION])["value"]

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
