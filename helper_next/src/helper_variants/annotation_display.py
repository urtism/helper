"""Transcript and gene representatives for the Variants table."""

# Ensembl VEP consequence order within each impact tier.
# https://static.ensembl.org/info/genome/variation/prediction/predicted_data.html
_CONSEQUENCES = {
    "HIGH": (
        "transcript_ablation", "splice_acceptor_variant", "splice_donor_variant", "stop_gained",
        "frameshift_variant", "stop_lost", "start_lost", "transcript_amplification",
        "feature_elongation", "feature_truncation",
    ),
    "MODERATE": ("inframe_insertion", "inframe_deletion", "missense_variant", "protein_altering_variant"),
    "LOW": (
        "splice_donor_5th_base_variant", "splice_region_variant", "splice_donor_region_variant",
        "splice_polypyrimidine_tract_variant", "incomplete_terminal_codon_variant",
        "start_retained_variant", "stop_retained_variant", "synonymous_variant",
    ),
    "MODIFIER": (
        "coding_sequence_variant", "mature_mirna_variant", "5_prime_utr_variant", "3_prime_utr_variant",
        "non_coding_transcript_exon_variant", "intron_variant", "nmd_transcript_variant",
        "non_coding_transcript_variant", "coding_transcript_variant", "upstream_gene_variant",
        "downstream_gene_variant", "tfbs_ablation", "tfbs_amplification", "tf_binding_site_variant",
        "regulatory_region_ablation", "regulatory_region_amplification", "regulatory_region_variant",
        "intergenic_variant", "sequence_variant",
    ),
}
_IMPACT_ORDER = {impact: rank for rank, impact in enumerate(_CONSEQUENCES)}
_TERM_ORDER = {term: (impact, rank) for impact, terms in _CONSEQUENCES.items() for rank, term in enumerate(terms)}
_UNKNOWN = len(_IMPACT_ORDER)
_PROXIMAL = {"upstream_gene_variant", "downstream_gene_variant", "intergenic_variant"}


def _effect(annotation):
    terms = {term.strip().lower() for term in annotation["consequence"].split("&")} - {""}
    known = min((_TERM_ORDER[term] for term in terms if term in _TERM_ORDER),
                key=lambda pair: (_IMPACT_ORDER[pair[0]], pair[1]), default=("", 99))
    impact = annotation["impact"].strip().upper()
    if impact not in _IMPACT_ORDER:
        impact = known[0]
    return (_IMPACT_ORDER.get(impact, _UNKNOWN), known[1] if impact == known[0] else 99), impact


def _transcript_status(annotation):
    fields = annotation["fields"]
    mane = str(fields.get("MANE") or "").strip().lower().replace("_", " ")
    absent = {"", ".", "-", "0", "no", "false"}
    if str(fields.get("MANE_SELECT") or "").strip().lower() not in absent or mane in {"select", "mane select"}:
        return 0, "MANE Select"
    plus = str(fields.get("MANE_PLUS_CLINICAL") or "").strip().lower() not in absent or mane in {
        "plus clinical", "mane plus clinical",
    }
    labels = [label for label, active in (("Canonical", annotation["canonical"]), ("MANE Plus Clinical", plus)) if active]
    return (1 if annotation["canonical"] else 2), " · ".join(labels)


def gene_summaries(annotations):
    """Keep one representative and the strongest higher-impact alternative per gene."""
    groups = {}
    for annotation in annotations:
        gene = str(annotation["gene"] or "").strip()
        if gene in {"", ".", "-"}:
            continue
        groups.setdefault(gene.upper(), []).append(annotation)

    summaries = []
    for group in groups.values():
        candidates = [row for row in group if row["transcript"]] or group
        ranked = [(row, *_effect(row)) for row in candidates]
        main, rank, impact = min(ranked, key=lambda entry: (_transcript_status(entry[0])[0], entry[1]))
        main_accession = main["transcript"].split(".")[0]
        alternative = min(((row, effect, tier) for row, effect, tier in ranked if row["transcript"]
                           and row["transcript"].split(".")[0] != main_accession and effect < rank),
                          key=lambda entry: entry[1], default=None)
        summary = {key: main[key] for key in ("transcript", "consequence", "hgvsc", "hgvsp", "exon_intron")}
        summary.update(gene=main["gene"].strip(), transcript_type=_transcript_status(main)[1],
                       impact=impact, impact_rank=rank[0],
                       overlaps=any(set(row["consequence"].lower().split("&")) - _PROXIMAL - {"", "."}
                                    for row in group))
        if alternative:
            row, _, tier = alternative
            summary["more_severe_transcript"] = dict(
                transcript=row["transcript"], transcript_type=_transcript_status(row)[1],
                consequence=row["consequence"], impact=tier,
            )
        summaries.append(summary)
    return sorted(summaries, key=lambda row: (row["impact_rank"], not row["overlaps"], row["gene"].upper()))
