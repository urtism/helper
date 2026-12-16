# Struttura dell’interpretazione ACMG in Helper

Usa questo riferimento per orientarti prima di modificare il modulo ACMG. Individua il blocco coinvolto, cerca la funzione indicata con `rg -n` e leggi quella funzione, i suoi chiamanti diretti e il test pertinente. Le cartelle e i file in tabella sono punti di ingresso per attività diverse.

## Struttura attuale

```text
Risultati della run → indice SQLite → allele, trascritto e contesto clinico
                                             ↓
Browser (via API) e preparazione in background → registro in acmg_evaluation.py
                                             ↓
                                  PVS1 e BA1/BS1/PM2
                                             ↓
                          Criteri applicati → punteggio e classe
                                             ↓
                             Riepilogo o scheda salvata
```

I criteri automatici sono **PVS1, BA1, BS1 e PM2**. La scheda accetta anche criteri inseriti manualmente. Il contesto della scheda identifica campione, allele con build, trascritto, gene, malattia ed ereditarietà. L’automatico sceglie un trascritto rappresentativo per gene e valuta i contesti disponibili.

| Blocco | Responsabilità e punti di ingresso |
| --- | --- |
| **Browser** | Apre il dettaglio della variante e la scheda ACMG. La scheda mostra le proposte automatiche e raccoglie i criteri applicati. [Browser](../../helper_next/src/helper_variants/web/static/variant-browser.js) · [Scheda](../../helper_next/src/helper_variants/web/static/acmg-classification.js) |
| **Indice, contesto e fonti** | L’indice in `results/VARIANT_VIEWER/variants.sqlite` contiene campioni, chiamate, alleli e annotazioni per trascritto. `acmg_context.build()` costruisce i contesti gene–malattia. `SourceManager` accede alle fonti di evidenza. [Indice](../../helper_next/src/helper_variants/indexer.py) · [Dettaglio API](../../helper_next/src/helper_next/api/variants.py) · [Contesto](../../helper_next/src/helper_next/core/acmg_context.py) · [Fonti](../../helper_next/src/helper_next/core/acmg_sources.py) |
| **Orchestrazione** | La rotta `/api/acmg-calculator/classification/automatic` chiama `acmg_evaluation.evaluate_automatic()`. La preparazione della run e lo script di recupero delle annotazioni chiamano `prepare_automatic_classification()` nello stesso modulo del `core`. `AUTOMATIC_EVALUATORS` elenca i codici e le funzioni. PVS1 prepara lo snapshot molecolare. BA1/BS1/PM2 leggono le frequenze correnti all’apertura del dettaglio e nei lotti della tabella. [Servizio](../../helper_next/src/helper_next/core/acmg_evaluation.py) · [API ACMG](../../helper_next/src/helper_next/api/acmg_calculator.py) · [Preparazione](../../helper_next/src/helper_variants/run_evidence.py) · [Coda persistente](../../helper_next/src/helper_next/core/acmg_work_queue.py) |
| **PVS1** | `acmg_evaluation.prepare_pvs1_input()` prepara l’input. Il meccanismo e l’impatto molecolare forniscono le evidenze. `calculate_pvs1()` produce l’esito e la forza calcolata. `acmg_evaluation.pvs1_response()` applica la policy provvisoria e l’eventuale forza manuale. [Meccanismo](../../helper_next/src/helper_next/core/acmg_pvs1_mechanism.py) · [Impatto](../../helper_next/src/helper_next/core/acmg_molecular_impact.py) · [Motore](../../pvs1/calculator.py) |
| **BA1, BS1, PM2** | `acmg_population_rules.select()` sceglie il profilo per il contesto. `acmg_population.evaluate()` valuta i tre criteri sulle frequenze gnomAD e rende trasferibile al massimo un criterio di popolazione. `PopulationReader` legge a lotti e riapplica le frequenze ai risultati molecolari riutilizzati. [Profili](../../helper_next/src/helper_next/core/acmg_population_rules.py) · [Valutatore](../../helper_next/src/helper_next/core/acmg_population.py) · [Lettura automatica](../../helper_next/src/helper_next/core/acmg_population_automatic.py) |
| **Combinazione e archivi** | `AutomaticOutcome` porta proposte, dettagli del valutatore e indicazioni di revisione. `combine_automatic()` raccoglie le proposte e passa i criteri applicabili a `combine()`. Il registro associa ogni provenienza al formato del suo riferimento e al controllo eseguito da `verify_worksheet()` prima di salvare. `worksheet_needs_review()` usa i controlli registrati quando si riapre una scheda e quando l’automatico stabilisce se può riusarla. Revisioni utente e cache automatica sono conservate in tabelle distinte di `results/INTERPRETATIONS/interpretations.sqlite`. [Combinatore](../../helper_next/src/helper_next/core/acmg_classification.py) · [Verifiche](../../helper_next/src/helper_next/core/acmg_evaluation.py) · [Revisioni](../../helper_next/src/helper_next/core/acmg_classification_store.py) · [Cache automatica](../../helper_next/src/helper_next/core/acmg_automatic_store.py) · [Archivio evidenze](../../helper_next/src/helper_next/core/acmg_evidence_store.py) |

## Persistenza dei criteri automatici

1. Ogni valutatore conserva l’esito per il proprio contesto, insieme a una firma ricavata dagli input effettivi e dalla versione delle regole. Alla lettura riusa l’esito con la stessa firma. Calcola e salva quello corrente quando la firma cambia o il risultato manca.
2. PVS1 usa il risultato molecolare in `automatic_classifications`. Il calcolatore PVS1 conserva il risultato di base per la policy selezionata e applica a parte l’eventuale forza manuale. I risultati tengono conto di annotazione, meccanismo e risorse di riferimento usate.
3. BA1, BS1 e PM2 sono conservati insieme in `evaluator_results` perché condividono il profilo e i controlli tra criteri di popolazione. La firma usa i dati gnomAD qualificati, il profilo applicato, la copertura della policy e l’eventuale verifica allelica. L’orario di acquisizione gnomAD è escluso. Una variazione delle frequenze o delle soglie aggiorna gli esiti di popolazione. Il combinatore riapplica le condizioni che dipendono dagli altri criteri.
4. Le vecchie run popolano `evaluator_results` al primo utilizzo dei rispettivi contesti. Il dettaglio, le letture in lotti della tabella e la verifica al salvataggio condividono gli esiti di popolazione. In tabella gli esiti molecolari obsoleti vengono omessi fino alla valutazione nel dettaglio o alla preparazione della run. I guasti temporanei di acquisizione restano ripetibili.
5. La scheda dell’utente conserva le revisioni scelte e i riferimenti alle evidenze originali. Se cambia una dipendenza automatica, Helper può segnalare la scheda per revisione e mostrare la proposta aggiornata nel dettaglio.

[Archivio dei valutatori](../../helper_next/src/helper_next/core/acmg_evaluator_store.py) · [Firma delle frequenze](../../helper_next/src/helper_next/core/acmg_population_automatic.py)

## Direzione proposta per modifiche future

1. **Estendere il registro.** Per un nuovo valutatore in lettura, aggiungere una voce `AutomaticEvaluator` con i codici e una funzione che costruisce il lettore per il lotto. Usare l’archivio `results` fornito al lettore per conservare l’esito con la firma degli input. Il lettore restituisce un `AutomaticOutcome`. Per salvare una proposta automatica, registrare una `CriterionOrigin` con il campo del riferimento e il controllo che verifica evidenza, contesto e forza. Registrare anche `needs_review` quando serve confrontare le evidenze archiviate con quelle correnti. PVS1 scrive lo snapshot molecolare. Preservare le provenienze e i riferimenti già salvati.
2. **Valutazione indipendente e combinazione esplicita.** Dare a ciascun valutatore il contesto e le evidenze pertinenti. A parità di dati e versione della regola, l’esito individuale deve essere uguale in esecuzione isolata o insieme agli altri criteri. Valutatori diversi possono condividere una lettura. Il punteggio usa i criteri applicati e i controlli di combinazione, per esempio PVS1 splice con PP3. Conservare la differenza tra forza calcolata, forza applicata e revisione richiesta.
3. **Ottimizzare il lavoro ripetuto.** Conservare il riuso molecolare e le letture in batch. Misurare separatamente caricamento delle evidenze, valutazione e risposta della tabella prima di intervenire sui tempi. Se si introduce una nuova cache, usare le dipendenze effettive del risultato, comprese le revisioni delle fonti e delle regole. Per esempio, una soglia di popolazione aggiornata incide sui criteri di popolazione, mentre fase o segregazione richiedono anche l’identità del campione o della famiglia.

Il caso di prova per la modularità è un nuovo criterio che usa evidenze già disponibili. Il cambiamento dovrebbe concentrarsi sul valutatore, sulla sua registrazione e sui test. Una nuova fonte o una regola di interazione tra criteri coinvolge rispettivamente il blocco delle fonti o quello della combinazione.

## Letture e verifiche mirate

| Tipo di modifica | Da dove iniziare | Verifica pertinente |
| --- | --- | --- |
| Regola PVS1 | `pvs1/calculator.py` e le funzioni PVS1 in `acmg_evaluation.py` | [Test PVS1](../../tests/test_pvs1_calculator.py) |
| Regola o profilo di popolazione | `acmg_population.evaluate()` o `acmg_population_rules.select()` | [Test popolazione](../../tests/test_acmg_population.py) e il test del profilo o della condizione interessati |
| Punteggio, conflitti, revisioni | `acmg_classification.combine()`, `verify_worksheet()` o `worksheet_needs_review()` | [Test classificazione](../../tests/test_acmg_classification.py) · [Test di salvataggio e riapertura](../../tests/test_acmg_automatic.py) |
| Percorso automatico, cache o coda | `acmg_evaluation.evaluate_automatic()`, `automatic_view()` o `acmg_automatic_store.prepare_run()` | [Test automatico](../../tests/test_acmg_automatic.py) · [Test coda](../../helper_next/tests/test_acmg_work_queue.py) · [Test registro e lettura di popolazione](../../tests/test_acmg_population_automatic.py) |

Per un nuovo valutatore, verifica l’esito in isolamento e nel flusso automatico e l’interazione con i criteri già applicati. Per cambi a cache o coda, verifica il riuso, l’effetto di un aggiornamento alle fonti e la ripresa della preparazione. Per misure di prestazione, usa le procedure nelle note sul [benchmark della coda](../../docs/ACMG_INDEXED_QUEUE.md) e sulla [scalabilità](../../docs/ACMG_SCALABILITY_100_GENOMES.md), tenendo conto di ciò che ciascun benchmark misura.
