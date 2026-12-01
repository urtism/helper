# Coda ACMG persistente e indicizzata

Implementata il 13 novembre 2026 in `acmg_work_queue.py`, consumata da
`acmg_automatic_store.prepare_run`. La fase automatica non ripete più il
DISTINCT/join sull'intera coorte per selezionare ogni lotto di 50 lavori.
Regole cliniche, snapshot e interpretazioni manuali mantengono la semantica
precedente. Sono aggiunte tabelle ausiliarie all'indice locale delle varianti;
VCF, configurazioni e strutture delle schede cliniche non cambiano.

## Persistenza e ripresa

- `acmg_jobs` contiene soltanto campione, variante, revisione del lavoro, stato
  completato ed errori: nessun duplicato di annotazioni o evidenze cliniche.
  Chiave primaria composta, senza rowid; indice parziale dei soli pendenti e
  indice per le invalidazioni di una variante condivisa.
- `acmg_job_queue` conserva contatori, versione delle dipendenze globali e
  cursore di costruzione. I contatori evitano COUNT/DISTINCT dell'intera coorte
  a ogni riapertura. L'indice parziale rende disponibile il prossimo lotto
  senza scorrere i lavori già completati.
- La costruzione legge fino a 10.000 varianti distinte per analisi, usando
  l'indice esistente delle chiamate per analisi/variante. Deduplica chiamanti e
  analisi dello stesso campione. Ogni blocco e il relativo cursore committano
  insieme; anche la costruzione può essere interrotta e ripresa.
- I worker restano limitati a quelli configurati, con al massimo il doppio
  dei lavori in volo. Il writer esistente conserva le scritture dei risultati
  in batch. Le ricevute della coda vengono salvate dopo il completamento del
  worker e il commit del risultato. Errori applicativi vengono conteggiati
  e producono lo stato `partial`; errori del writer lasciano i lavori pendenti.
- Se il processo termina dopo il commit del risultato e prima della ricevuta,
  il lavoro viene rivisitato e riusa la cache verificata esistente. Se termina
  dopo la ricevuta e prima del checkpoint JSON, la coda conserva il progresso:
  i contatori JSON vengono ricostruiti dalla coda. La garanzia è di consegna
  almeno una volta, con cache riutilizzabile, non una transazione distribuita.
- Le run preesistenti costruiscono la coda alla prima preparazione. Il vecchio
  cursore JSON non esclude lavori dalla nuova coda; i risultati già validi sono
  riutilizzati dalla cache. La firma della preparazione passa alla versione 3,
  quindi una preparazione precedente richiede una prima nuova passata.
- Se manca l'archivio dei risultati, i lavori vengono riaperti per ricostruirlo.

## Aggiornamenti degli input

Trigger installati alla prima creazione della coda registrano chiavi deduplicate
in `acmg_job_changes`, nella stessa transazione degli input. Un rollback degli
input annulla anche le ricevute e l'avanzamento della revisione degli input.
La sincronizzazione consuma fino a 100 chiavi per transazione; non conserva
in memoria tutte le osservazioni interessate.

| Modifica | Lavori da riconciliare |
| --- | --- |
| Chiamata: inserimento, rimozione, genotipo/qualità/metadati | Coppia campione-variante interessata |
| Annotazione o dato biologico della variante | Campioni portatori della variante |
| Analisi spostata/rimossa, dati del campione | Appartenenza dei campioni interessati |
| Metadati di una release di annotazione | Varianti annotate con quella release |
| Soli binding `gnomad_enrichment` o UPDATE senza cambiamenti | Nessuna invalidazione della coda PVS1 attuale |
| Dipendenze globali, riferimenti, versioni di regole | Nuova passata su tutti i lavori |
| Retry esplicito con `force=True` | Riapertura di tutti i lavori, senza ricostruire l'appartenenza |

Vengono aggiunti i nuovi lavori e rimossi quelli senza chiamate valide o con
alleli non supportati. Le modifiche possono riaprire anche una chiave precedente
al vecchio cursore JSON. Revisione del lavoro e ricevute degli input impediscono
di confermare un risultato diventato obsoleto durante la valutazione.

La firma globale usa le dipendenze biologiche esistenti del motore automatico.
Un aggiornamento del catalogo gene-malattia è per ora un'invalidazione globale
della coda; la cache dei risultati continua a verificare le dipendenze specifiche
dei geni. La selezione delle sole coppie legate a geni modificati richiederebbe
un ulteriore registro delle dipendenze esterne. La coda attuale prepara PVS1;
un futuro motore automatico delle frequenze dovrà aggiungere le proprie
dipendenze e invalidazioni.

Gli endpoint di stato riconoscono input o riferimenti modificati e mantengono
la ripresa dei lavori interrotti. La proprietà del processo resta affidata al
lock di preparazione già esistente. La coda non introduce lavoratori distribuiti.

## Benchmark della coda effettiva

```bash
PYTHONPATH=helper_next/src python scripts/benchmark_acmg_scalability.py \
  --probe preparation --samples 100 --calls 1000000 \
  --output /tmp/helper-acmg-indexed-queue-100-genomes.json
```

Una fixture sintetica con 100 campioni, un milione di chiamate e 10.000 alleli
condivisi. Nessun calcolo molecolare, rete o genoma reale. Cache del sistema
operativo riscaldata; connessione SQLite riutilizzata. Le misure di sola lettura
e del ciclo di consegna/ricevuta sono distinte. Il ciclo misura 40 lotti diversi,
non 40 conferme dello stesso lavoro. Database temporaneo con journal predefinito;
filesystem, WAL e carichi concorrenti possono cambiare i tempi.

| Misura | Risultato |
| --- | ---: |
| Vecchia selezione di 50 lavori, mediana inizio/metà/fine | 701 / 630 / 556 ms |
| Costruzione completa della coda effettiva | 13,078 s |
| Spazio aggiuntivo della coda e degli indici | 33.914.880 byte, circa 34 MB |
| Lettura di 50 pendenti, p50 / p95 | 0,190 / 0,207 ms |
| Recupero + sincronizzazione ricevute + commit di 50 completamenti, p50 / p95 | 6,999 / 9,713 ms |
| Picco RSS del processo benchmark | circa 42,5 MiB |

EXPLAIN mostra l'utilizzo di `acmg_jobs_pending`, senza join delle chiamate o
ordinamenti temporanei. La query scorre i primi 50 elementi dell'indice dei
pendenti; non l'intera coda. Il prototipo precedente da 0,025 ms conteneva due
sole colonne e non registrava revisioni o completamenti: la misura di 0,190 ms
riguarda il codice effettivamente integrato.
I dati grezzi sono in [ACMG_INDEXED_QUEUE_BENCHMARK.json](ACMG_INDEXED_QUEUE_BENCHMARK.json).

## Verifica funzionale

130 test superati nelle suite di coda, preparazione parallela, automatico ACMG,
preparazione della run, store/indicizzazione/query delle varianti, enrichment e
API. Coprono anche rollback, modifiche durante il calcolo, contatori idempotenti,
assenza dell'archivio dei risultati e checkpoint persi dopo il commit. I test
HTTP sono stati eseguiti fuori dal sandbox, che bloccava il risveglio dell'event
loop dai thread anche in un esempio minimo di asyncio. Controlli di sintassi e
`git diff --check` superati. Non eseguiti la suite completa del repository, test
browser o elaborazioni di WGS reali.

## Limiti che restano

Questo intervento riguarda la fase ACMG. L'acquisizione gnomAD iniziale rimane
via API e la fase delle frequenze visita ancora gli alleli distinti della run.
L'ordinamento iniziale della tabella per priorità e gli snapshot automatici
completi restano gli altri interventi descritti nella
[verifica dei 100 genomi](ACMG_SCALABILITY_100_GENOMES.md).
Il benchmark non certifica la durata di classificazione di 100 WGS.
