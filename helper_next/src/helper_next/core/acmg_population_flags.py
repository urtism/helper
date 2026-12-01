"""Criterion-specific annotation policy; never alter source flags or FILTER."""

FUNCTIONAL = {
    "lc_lof": "perdita di funzione annotata a bassa confidenza",
    "lof_flag": "avviso sull'annotazione della perdita di funzione",
}
WARNING_PREFIX = "ANNOTAZIONE LoF gnomAD: "
REGIONAL = {"lcr": "regione a bassa complessità", "segdup": "duplicazione segmentale"}
REGIONAL_WARNING_PREFIX = "REGIONE COMPLESSA gnomAD: "
# Source: gnomAD v4 release / variant QC documentation. HELPER evaluates these
# FILTER values as warnings under the explicit local policy, retaining all facts.
FILTER_WARNING_PREFIX = "QUALITÀ gnomAD: "
FILTER_DESCRIPTIONS = {
    "AS_VQSR": "la chiamata dell'allele non supera il controllo di qualità gnomAD: possibile artefatto secondo VQSR allele-specifico",
    "VQSR": "possibile artefatto secondo il modello di qualità VQSR",
    "RF": "possibile artefatto secondo il modello di qualità Random Forest",
    "AC0": "nessun genotipo alternativo supera i filtri di qualità; non equivale ad assenza affidabile dell'allele",
    "InbreedingCoeff": "eccesso di eterozigoti rispetto all'atteso, con possibile artefatto di allineamento/chiamata",
}


def _filter_key(flag):
    return next((name for name in FILTER_DESCRIPTIONS if isinstance(flag, str)
                 and name.casefold() == flag.casefold()), None)


def blocking_filters(filters):
    return [flag for flag in filters if not _filter_key(flag)] if isinstance(filters, list) else filters


def filters_usable(filters):
    return isinstance(filters, list) and not blocking_filters(filters)


def filter_warnings(filters, label):
    names = sorted({key for flag in filters if (key := _filter_key(flag))}) if isinstance(filters, list) else []
    return [FILTER_WARNING_PREFIX + label + " · " + name + " — " + FILTER_DESCRIPTIONS[name]
            + ". Filtro trattato come avviso dalla policy locale; l'esito usa i dati disponibili "
            "e non certifica il superamento del controllo di qualità gnomAD." for name in names]


def filter_problem(filters, label):
    details = [str(flag) + (" — " + FILTER_DESCRIPTIONS[flag] if isinstance(flag, str)
                           and flag in FILTER_DESCRIPTIONS else "") for flag in filters]
    return "Filtri di qualità " + label + " non PASS: " + "; ".join(details)


def _functional(flag):
    return isinstance(flag, str) and flag.casefold() in FUNCTIONAL


def blocking(flags, *, allow_regional=False):
    """Regional annotations are advisory only for benign frequency criteria."""
    return [flag for flag in flags if not (_functional(flag) or _filter_key(flag) or (
        allow_regional and isinstance(flag, str) and flag.casefold() in REGIONAL))] if isinstance(flags, list) else flags


def usable(flags, *, allow_regional=False):
    """Require an explicit list, including when it contains no flags."""
    return isinstance(flags, list) and not blocking(flags, allow_regional=allow_regional)


def region_problem(*flag_lists):
    names = sorted({flag.casefold() for flags in flag_lists if isinstance(flags, list)
                    for flag in flags if isinstance(flag, str) and flag.casefold() in REGIONAL})
    if names:
        return ("PM2 non valutabile: " + ", ".join(name + " (" + REGIONAL[name] + ")" for name in names)
                + ". Affidabilità della rilevazione dell'allele nella regione non documentata; "
                "la sola copertura adeguata non dimostra la mappabilità né un'assenza affidabile")


def warnings(*flag_lists):
    names = {flag.casefold() for flags in flag_lists if isinstance(flags, list)
             for flag in flags if _functional(flag)}
    regions = {flag.casefold() for flags in flag_lists if isinstance(flags, list)
               for flag in flags if isinstance(flag, str) and flag.casefold() in REGIONAL}
    return ([WARNING_PREFIX + name + " — " + FUNCTIONAL[name]
             + ". Frequenze valutate con i controlli di qualità del dataset." for name in sorted(names)]
            + [REGIONAL_WARNING_PREFIX + name + " — " + REGIONAL[name]
               + ". Possibili artefatti di allineamento/chiamata: BA1/BS1 usano solo dati che superano "
               "i controlli del dataset; PM2 non viene attivato senza verifica dell'affidabilità nel locus."
               for name in sorted(regions)]
            + filter_warnings([flag for flags in flag_lists if isinstance(flags, list) for flag in flags], "flag della variante"))
