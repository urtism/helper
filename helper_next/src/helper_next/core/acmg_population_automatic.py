"""Fresh population evidence over durable molecular results; never fetch or write.

Population changes must not invalidate the expensive PVS1 computation cache.
Each caller owns a bounded, request-local reader, shared across its contexts.
"""
import copy
import sqlite3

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

    def apply(self, molecular):
        """Combine fresh frequencies while keeping molecular provenance intact."""
        result = copy.deepcopy(molecular)
        base = result["assessment"]
        try:
            evaluated = self.evaluate(result["identity"])
            # Durable PVS1_AUTO rows deliberately have no short-lived save ticket.
            # Score their validated code/strength, then retain the original rows;
            # a browser request reissues its ticket from the molecular snapshot.
            original = {row["code"]: row for row in base["criteria"] if row["code"] not in rules.CODES}
            scoring = [{"code": row["code"], "strength": row["strength"]} for row in original.values()]
            conflicts = population.context_conflicts(evaluated, scoring + evaluated["criteria"])
            if conflicts:
                evaluated["criteria"] = [row for row in evaluated["criteria"] if row["code"] not in conflicts]
                for row in evaluated["results"]:
                    if row["code"] in conflicts:
                        row.update(status="NOT_MET", reason=conflicts[row["code"]])
            assessment = classification.combine(scoring + evaluated["criteria"])
            assessment["criteria"] = [original.get(row["code"], row) for row in assessment["criteria"]]
            assessment["requires_review"] |= base["requires_review"] or evaluated["requires_review"]
            assessment["warnings"] = list(dict.fromkeys(base["warnings"] + assessment["warnings"] + evaluated["warnings"]))
            result["assessment"] = assessment
            # Full evidence is reevaluated and archived by the explicit worksheet
            # save endpoint. Automatic views only need compact, current outcomes.
            result["population"] = {key: evaluated[key] for key in (
                "version", "evidence_id", "release", "dataset", "results", "requires_review", "warnings")}
            result["population"]["profile_id"] = (evaluated.get("profile") or {}).get("id")
            result["population"]["profile_label"] = (evaluated.get("profile") or {}).get("label")
            result["population"]["policy_type"] = (evaluated.get("profile") or {}).get("policy_type")
            result["population"]["coverage_status"] = (evaluated.get("policy_coverage") or {}).get("status")
            result["population"]["coverage_reason"] = (evaluated.get("policy_coverage") or {}).get("reason")
        except (KeyError, ValueError, TypeError, OSError, sqlite3.Error) as exc:
            result["population"] = {"error": str(exc), "requires_review": True}
            result["assessment"]["requires_review"] = True
            result["assessment"]["warnings"].append("Frequenze non valutabili: " + str(exc))
        return result
