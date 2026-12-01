"""Rebuild the population-only VCEP inventory from installed local artifacts.

No network or runtime imports. A checked row means an executable profile exists,
not that the complete VCEP or every alternative clinical route is implemented.
"""
import argparse
from collections import Counter
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
RESOURCES = ROOT / "helper_next/src/helper_next/core/resources"
FIRST_BATCH = {"GN006", "GN079", "GN082", "GN083", "GN104", "GN114", "GN116", "GN119", "GN121", "GN123", "GN124"}
CARDIOMYOPATHY_BATCH = {"GN095", "GN098", "GN099", "GN100", "GN101", "GN102", "GN103"}
PRIORITIES = {
    "GN013": ("P1", "LDLR: distinguere FAF/AF e le eccezioni fondatrici PM2; rivedere scelta dataset v4."),
    "GN009": ("P1", "TP53: conteggi minimi, bande, osservazioni in più gruppi e qualità/possibile ematopoiesi clonale."),
    "GN007": ("P1", "CDH1: denominatori globali/subpopolazioni e vie AC/AN PM2; verificare subset utilizzabile."),
    "GN089": ("P1", "APC: PM2 dipendente da AC; eccezioni a bassa penetranza e condizioni della specifica."),
    "GN005": ("P1", "Ipoacusia: separare contesti AD/AR, BS1 Supporting ed eccezioni degli alleli frequenti."),
    "GN023": ("P1", "Ipoacusia AR: eccezioni alleliche e conteggi/popoli previsti dalla fonte."),
    "GN092": ("P1 / dati", "BRCA1: subset non-cancer, copertura, assenza e BS1 Supporting; non sostituire con Joint non filtrato."),
    "GN097": ("P1 / dati", "BRCA2: subset non-cancer, copertura, assenza e BS1 Supporting; non sostituire con Joint non filtrato."),
    "GN088": ("P1 / dati", "RMRP: verifica profondità ≥20X per conteggi exome; eccezioni fondatrici PM2 valutate dal VCEP."),
    "GN011": ("P2 / motore", "ITGA2B/ITGB3: confidenza 99,99% e requisito AC; non reinterpretare come FAF95."),
    "GN019": ("P1", "MYOC: eccezione p.Gln368Ter e penetranza ridotta; conservare minimi AC/AN."),
    "GN122": ("P1", "CTLA4: minimi AC globali, diversi dai minimi nella popolazione FAF; PM2 AF totale."),
}
for namespace in ("GN095", "GN098", "GN099", "GN100", "GN101", "GN102", "GN103"):
    PRIORITIES[namespace] = ("P1", "Cardiomiopatie: trascrivere soglie e condizioni proprie del gene; riusare CI/AC/AN senza ereditare numeri MYH7.")


def build(resources=RESOURCES):
    catalog = json.loads((resources / "acmg_population_vcep_catalog.json").read_text())
    profiles = json.loads((resources / "acmg_population_vcep_profiles.json").read_text())["profiles"]
    profiles += json.loads((resources / "acmg_population_lynch.json").read_text())["profiles"]
    installed = {}
    for profile in profiles:
        installed.setdefault(profile["parameters"]["cspec_id"], []).append(profile)
    rows, counts = [], Counter()
    for entry in sorted(catalog["entries"], key=lambda e: (int(e["id"][2:]), e["ruleset"])):
        contexts = entry["contexts"]
        exact = [p for p in installed.get(entry["id"], []) if any(
            (p["gene"], p["disease"]) == (c["gene"], c["disease"])
            and (p["inheritance"] in c["inheritance"] or p.get("parameters", {}).get("context_mapping"))
            for c in contexts)]
        genes = ", ".join(sorted({c["symbol"] for c in contexts})) or "—"
        if exact:
            state, priority = "[x] Profilo installato", "attivo"
            codes = ", ".join(sorted({code for p in exact for code in p["criteria"]}))
            note = f"{len(exact)} contesti; {codes}."
            unavailable = sorted({code for p in exact for code in p.get("unavailable_criteria", {})})
            if unavailable:
                note += " Criteri sospesi/non applicabili: " + ", ".join(unavailable) + "."
            conditions = []
            rules = [rule for p in exact for rule in p['criteria'].values()]
            if any(rule.get('required_subset') for rule in rules): conditions.append('subset non-cancer acquisito separatamente con cache e release storiche; nessun riuso Joint v4')
            if any(rule.get('requires_source_review') for rule in rules): conditions.append('verifica documentata delle condizioni/eccezioni alleliche')
            if any(rule.get('requires_sex_specific') for rule in rules): conditions.append('conteggi per sesso espliciti e coerenti')
            if any(rule.get('minimum_coverage') or rule.get('minimum_exome_coverage') for rule in rules): conditions.append('copertura richiesta dalla fonte')
            if any(p.get('parameters',{}).get('context_mapping') for p in exact): conditions.append('mappatura ereditarietà con fonte esplicita')
            if any(p.get('parameters',{}).get('source_basis')=='PUBLISHED_VERSION_HTML' for p in exact): conditions.append('versione HTML pubblicata verificata separatamente dal JSON riaperto')
            if conditions: note += ' Condizioni: ' + '; '.join(conditions) + '.'
            if entry["id"] in FIRST_BATCH:
                note += " Prima tranche verificata il 18/11/2026; vie extra/validazione clinica restano separate."
            if entry["id"] in CARDIOMYOPATHY_BATCH:
                note += " Cardiomiopatie verificate il 18/11/2026; upper CI e quattro vie AC/AN; solo contesti AD espliciti."
                if entry["id"] in {"GN102", "GN103"}:
                    note += " Cautela MYL2/MYL3 recessivi conservata; nessuna soglia AD estesa ad AR."
            if entry["id"] in {"GN115", "GN137", "GN138", "GN139"}:
                note += " Usa HTML v2.0 pubblicato, distinto dal JSON corrente riaperto; verifica fondatrici richiesta."
            status = "installed"
        elif entry['id'] in {'GN001','GN015','GN018'}:
            state, priority, status = "[ ] Modello dedicato", "modello", "model"
            note = {'GN001':'Documento generale ACMG, non un VCEP gene-specifico; coperto dalle politiche generali/locali.',
                    'GN015':'VCEP mitocondriale: richiede eteroplasmia, aplogruppi e modello mtDNA; non convertibile in soglie nucleari.',
                    'GN018':'VCEP somatico/mosaico AKT3/MTOR/PIK3CA/PIK3R2: servono tessuto e VAF; ereditarietà assente e testo PM2 ambiguo (≥1). Nessuna inferenza AD.'}[entry['id']]
        elif not entry["released"]:
            state, priority, status = "[ ] Pubblicazione da verificare", "fonte", "release"
            note = "JSON corrente non Released: cercare una versione pubblicata verificabile, senza attivare questa revisione."
        elif not contexts or any(not c.get("gene") for c in contexts):
            state, priority, status = "[ ] Fuori motore attuale", "modello", "model"
            note = "Specifica generale/mitocondriale senza un contesto HGNC eseguibile; serve modello dedicato."
        elif not any(c["inheritance"] for c in contexts):
            state, priority, status = "[ ] Contesto da risolvere", "mappatura", "context"
            note = "Ereditarietà mancante o semidominante non rappresentata; non inferire AD/AR."
        else:
            state, status = "[ ] Da tradurre e verificare", "pending"
            priority, note = PRIORITIES.get(entry["id"], ("P2", "Rivedere testo integrale, dati, eccezioni, metrica, conteggi e release prima di trascrivere le regole."))
            if entry["id"] not in PRIORITIES and any(mode.startswith("X_LINKED") for c in contexts for mode in c["inheritance"]):
                priority, note = "P2 / dati", "Valutare criteri abilitabili; frequenze/assenza per sesso richiedono dati aggiuntivi. GRCh38 non-PAR soltanto."
        counts[status] += 1
        source = exact[0]["source"] if exact else entry["source"]
        rows.append(f"| {state} | {priority} | [{entry['id']} v{entry['version']}]({source}) · `{entry['ruleset']}` | {genes} | {note} |")
    lines = [
        "# TODO VCEP: criteri di frequenza BA1 / BS1 / PM2", "",
        "Inventario generato dai file installati, aggiornato al **20 novembre 2026**. Ambito: soli criteri di frequenza, non l'intero VCEP.",
        "Tutti i 130 ruleset/127 documenti CSpec sono stati ricontrollati nelle fonti ufficiali il 18–19/11/2026: contenuti di frequenza invariati. Le versioni pubblicate dei documenti riaperti sono verificate con HTML, storico, data e DOI; non viene forzato lo stato Released del JSON.", "",
        f"**{len(profiles)} profili eseguibili**, {len(catalog['entries'])} ruleset da {len({e['id'] for e in catalog['entries']})} documenti. Stato per ruleset: "
        + "; ".join(f"{key}: {value}" for key, value in sorted(counts.items())) + ".", "",
        "Una riga `[x]` indica che esiste almeno un profilo installato per quel ruleset: non certifica ogni contesto, via alternativa o validazione clinica.", "",
        "## Ordine di lavoro", "",
        "- [x] Inventario completo con fonti, versioni, priorità e impedimenti.",
        "- [" + ("x" if FIRST_BATCH <= set(installed) else " ") + "] Prima tranche: ADA, DCLRE1C, IL7R, JAK3, RAG1, RAG2; PAH; GP1BA, GP1BB, GP9; CYP1B1.",
        "- [" + ("x" if CARDIOMYOPATHY_BATCH <= set(installed) else " ") + "] Cardiomiopatie: MYBPC3, TNNI3, TNNT2, TPM1, ACTC1, MYL2, MYL3; otto contesti AD (TNNT2 HCM/DCM), soglie proprie, upper CI e AC/AN verificati nelle rispettive fonti.",
        "- [x] Oncologia: TP53, APC, CDH1; conteggi globali/condizionali, CI 99,99%, controlli di subset e copertura.",
        "- [x] LDLR, MYOC, ipoacusia AD/AR, CTLA4 e tutti gli altri ruleset nucleari traducibili: ricette esplicite e condizioni della fonte.",
        "- [x] Profili semidominanti GCK/FOXN1 e percorsi X-linked con conteggi per sesso espliciti; mai usare AF totale per una soglia sui maschi.",
        "- [x] Versioni pubblicate DICER1, MECP2, KCNQ1, SERPINC1, VWF AD/AR: HTML e storico verificati senza modificare lo stato del catalogo.",
        "- [x] Copertura del sito per SNV: collegati i dati esomici v4 e genomici v3 già in cache alle condizioni Joint di PM2 (DICER1, ATM, PALB2, HBB/HBA2); entrambi i componenti devono superare la soglia, con versioni distinte visibili nella scheda e nell'audit. Nessuna media Joint o AN ricostruiti.",
        "- [x] APC/BRCA1/BRCA2: acquisizione non-cancer dedicata, cache per allele/cohort/release, proiezione NCBI verificata e conteggi esomici/genomici separati. APC PM2 inclusivo <=0.000003 per AC>1, come nella fonte.",
        "- [x] BRCA PM2: due ricerche alleliche complete e coperture regionali indipendenti >=25 per SNV; niente AC/AN inventati. La copertura API del cohort totale richiede verifica documentata dell'applicabilità al subset non-cancer (Appendix G).",
        "- [ ] Copertura misurata direttamente nel subset non-cancer e all-sites AN/valutabilità indipendente per l'assenza APC: la copertura del cohort totale non è etichettata come dato del subset; APC assente resta non valutabile senza denominatore.",
        "- [ ] Copertura dell'intero allele per indel e prova indipendente di valutabilità/assenza: la copertura del sito SNV non le sostituisce.",
        "- [ ] Dati aggiuntivi: copertura genica e per sesso quando assenti; le regole dipendenti rimangono non valutabili.",
        "- [ ] Modelli dedicati mitocondriale e somatico/mosaico (GN015/GN018), separati dal motore nucleare germinale.",
        "- [ ] Chiarimenti delle discrepanze nella fonte (BS1 GN023, DDX41 PM2, soglie TCF4/CDKL5/SCN/KCNQ1/PDHA1/ETHE1); non risolte scegliendo numeri arbitrari.",
        "- [ ] Estendere la validazione con varianti reali indipendenti per ciascun profilo; i test sintetici non costituiscono validazione clinica.", "",
        "## Regole per ciascun nuovo profilo", "",
        "- [ ] Verificare stato pubblicato, versione, contesto esatto e testo integrale BA1/BS1/PM2.",
        "- [ ] Fissare digest e trascrizione esplicita di metrica, confronto, conteggi, genotipi ed eccezioni.",
        "- [ ] Documentare separatamente i controlli conservativi HELPER e le vie non automatizzate.",
        "- [ ] Verificare confini, dati mancanti, discordanti, override locali, audit e riuso del calcolo PVS1.",
        "- [ ] Compilare i profili e aggiornare questo inventario. Il runtime usa soltanto indice/cache locali, senza importazioni di rete.", "",
        "## Inventario completo", "",
        "| Stato | Priorità | Fonte / ruleset | Geni | Copertura o lavoro necessario |",
        "| --- | --- | --- | --- | --- |", *rows, "",
        "Rigenerazione: `python scripts/build_acmg_population_vcep_todo.py`. Le priorità sono una valutazione di implementazione; `P2` non significa che le condizioni cliniche siano già state verificate.", "",
    ]
    return "\n".join(lines)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ROOT / "docs/ACMG_POPULATION_VCEP_TODO.md")
    args = parser.parse_args()
    args.output.write_text(build(), encoding="utf-8")
    print(args.output)
