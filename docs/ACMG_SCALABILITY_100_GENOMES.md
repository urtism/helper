# Verifica di scalabilità ACMG: 100 genomi

Data: 13 novembre 2026. La deduplicazione degli snapshot migliora archivio e
letture delle schede, ma **il percorso attuale non è ancora adatto alla
preparazione indiscriminata di 100 genomi interi**. Questa verifica aggiunge
benchmark e documentazione; non modifica il comportamento dell'applicazione.

Aggiornamento successivo: la [coda persistente indicizzata](ACMG_INDEXED_QUEUE.md)
è ora implementata. Le misure sotto della vecchia selezione dei lavori e del
prototipo rimangono la baseline; il nuovo report distingue prestazioni della
coda effettiva e commit dei completamenti. Restano gli altri limiti individuati.

## Carico di riferimento e limiti della verifica

Per dimensionare il sistema assumiamo 5 milioni di varianti per genoma, quindi
**500 milioni di osservazioni campione-variante** per 100 campioni. È un'ipotesi
di capacità, coerente con i 4,1–5 milioni di siti riportati dal
[1000 Genomes Project](https://doi.org/10.1038/nature15393), non il conteggio di
VCF reali. Un allele condiviso da 100 campioni produce un record biologico e
100 osservazioni; trascritti, malattie, modalità ereditarie e revisioni possono
moltiplicare ulteriormente i contesti interpretativi.

Il numero di alleli distinti deve essere misurato sui dati importati. Gli scenari
da 10/20/30 milioni riportati sotto sono esercizi di capacità, non una stima
della diversità di una specifica coorte. Non sono stati analizzati 100 WGS reali
e non è stata costruita una tabella da 500 milioni di righe.

Il benchmark offline usa 100 identificativi sintetici, la fixture gnomAD v4 e
il codice di valutazione/salvataggio reale per le schede di popolazione. Gli
alleli sintetici replicano la stessa distribuzione della fixture: servono per
misurare struttura e prestazioni, non per validare la classificazione clinica.
Gli altri test materializzano soltanto heads o chiamate sintetiche nello schema
reale. Non eseguono il motore molecolare completo.

## Riproduzione

```bash
PYTHONPATH=helper_next/src python scripts/benchmark_acmg_scalability.py \
  --samples 100 --contexts 2000 --heads 1000000 --calls 1000000 \
  --output /tmp/helper-acmg-scalability-100-genomes.json

PYTHONPATH=helper_next/src python scripts/benchmark_acmg_scalability.py \
  --probe preparation --samples 100 --calls 1000000 \
  --output /tmp/helper-acmg-scalability-preparation.json
```

Il test richiede alcuni minuti e crea soltanto database temporanei. Le letture
misurano tempi locali con cache del sistema operativo riscaldata; ogni lettura
di heads apre una nuova connessione SQLite e seleziona 50 posizioni casuali.
p50/p95 provengono da 40 ripetizioni, le query di preparazione originali da 5.
Non sono misure HTTP/browser, né test di utenti concorrenti o cache disco fredda.
Il processo conserva al massimo un piccolo batch di inserimento; non costruisce
un milione di assessment in memoria.
I risultati grezzi delle due esecuzioni sono in
[ACMG_SCALABILITY_100_GENOMES.json](ACMG_SCALABILITY_100_GENOMES.json).

## Risultati misurati

Ambiente locale: Python 3.12.2, SQLite 3.50.2, 28 CPU visibili. Questi test usano
un processo e non sono un test del parallelismo del motore ACMG. MB/GB/TB nella
tabella e nelle proiezioni sono decimali. Le misure dipendono da filesystem,
hardware e cache; il numero di CPU non rappresenta il carico impiegato.

| Test | Dati materializzati | Risultato |
| --- | --- | --- |
| Schede reali di popolazione | 100 campioni, 2.000 contesti, 2.000 alleli, una revisione | 9,63 MB run + 10,72 MB archivio condiviso |
| Valutazione + salvataggio interattivo seriale | Gli stessi 2.000 contesti | 111,7 s, circa 17,9 contesti/s |
| Dettaglio JSON | Una scheda dello stesso test | 2.372 byte compatto / 51.586 byte espanso |
| Heads compatte | 10.000 righe, 6,24 MB | Pagina casuale da 50: p50 1,264 ms / p95 3,388 ms |
| Heads compatte | 100.000 righe, 62,37 MB | Pagina casuale da 50: p50 1,484 ms / p95 3,705 ms |
| Heads compatte | 1.000.000 righe, 623,45 MB | Pagina casuale da 50: p50 1,481 ms / p95 2,784 ms |
| Selezione prossimo lotto automatico | 1.000.000 chiamate, 100 campioni, 10.000 alleli condivisi | p50 699 / 635 / 558 ms a inizio / metà / fine |
| Conteggio iniziale coppie distinte | Lo stesso milione di chiamate | p50 1.059 ms |
| Picco RSS dell'intero benchmark | Schede + heads + chiamate | circa 84,4 MiB |

Le heads sono state inserite direttamente in batch nello schema reale: **un
milione di heads non equivale a un milione di valutazioni ACMG complete**.
La query delle heads usa `classification_variant`; la selezione dei lavori
riporta invece `SCAN c USING COVERING INDEX idx_calls_variant` e
`USE TEMP B-TREE FOR DISTINCT`. Anche a fine coda resta una scansione delle
chiamate, non una ricerca dei soli 50 lavori successivi.

Nel secondo test la worklist sperimentale indicizzata richiede **1,658 s** per
costruire un milione di chiavi e **10,15 MB aggiuntivi**. Restituisce gli stessi
50 lavori in **0,023–0,025 ms di mediana**, usando una ricerca sulla chiave
primaria composta. Sono letture ripetute sulla stessa connessione, con pagine
riscaldate. La query originale, misurata sulla stessa connessione prima di
costruire la worklist, richiede ancora 0,56–0,70 s. Questo isola il beneficio
del recupero indicizzato; non accelera di per sé il calcolo dei criteri e non
costituisce ancora un'implementazione della coda nell'applicazione.

Il throughput di 17,9 contesti/s riguarda il salvataggio manuale con le sue
transazioni e la sola valutazione di popolazione. Non misura `CacheWriter`,
il motore automatico, PVS1 o il tempo necessario a classificare 100 genomi.
Il picco RSS limitato dimostra il comportamento a batch del benchmark; non
descrive il percorso di ordinamento per priorità dell'applicazione.

## Proiezioni di spazio, non misure su 100 WGS

Nel test completo ogni contesto occupa circa **4.817 byte nella run**, inclusi
revisione, heads e indici; ogni allele distinto circa **5.362 byte condivisi**.
La fixture nella cache gnomAD attuale occuperebbe **81.248 byte di solo JSON**
per allele. Quest'ultimo costo non è incluso nei 20,36 MB del test delle schede.

Con un contesto e una revisione per ciascuna delle 500 milioni di osservazioni,
la sola run delle schede arriverebbe per estrapolazione a **circa 2,41 TB**.
Questo numero comprende già le heads: non sommare altri 312 GB per le heads,
che sono una stima alternativa della sola tabella dei riepiloghi a quella scala.
Un archivio con sole interpretazioni selezionate sarebbe molto più piccolo.

| Scenario di alleli distinti | Archivio pubblico, rapporto misurato | Solo JSON cache gnomAD, se ogni allele fosse come la fixture |
| ---: | ---: | ---: |
| 10 milioni | circa 54 GB | circa 812 GB |
| 20 milioni | circa 107 GB | circa 1,62 TB |
| 30 milioni | circa 161 GB | circa 2,44 TB |

Formule: `spazio_run ≈ contesti × 4.817`,
`spazio_pubblico ≈ alleli_distinti × 5.362`,
`JSON_cache ≈ alleli_distinti × 81.248`, tutte in byte.
Sono proiezioni lineari di una fixture, non medie di gnomAD: record assenti,
numero di popolazioni, dati di coverage, profili e criteri diversi cambiano
molto il risultato. La colonna JSON non include indici/overhead SQLite; nuove
release conservate, revisioni e contesti aggiuntivi aumentano lo spazio.

## Limiti individuati nel codice

### Acquisizione delle frequenze

`helper_variants/run_evidence.py::_run` prepara tutte le varianti esplicite
supportate, indipendentemente dai filtri di visualizzazione.
`gnomad_enrichment.prepare_batch` riusa la cache condivisa e visita gli alleli
distinti della run: non effettua intenzionalmente 100 richieste per un allele
comune a 100 campioni. Tuttavia la prima acquisizione resta via GraphQL.

`gnomad_frequency._request_graphql` impone un intervallo tra gli inizi delle
richieste pari ad almeno `max(2.05, alias_precedenti * 0.61)` secondi; le query
di coverage pesano ancora di più. Nel caso favorevole di un alias per allele,
senza errori, proiezioni, coverage o subset aggiuntivi, il solo pacing implica:

| Alleli distinti da acquisire | Tempo teorico del solo pacing |
| ---: | ---: |
| 10 milioni | circa 71 giorni |
| 20 milioni | circa 141 giorni |
| 30 milioni | circa 212 giorni |

Sono limiti derivati dalla configurazione locale, non throughput misurati del
servizio gnomAD. Aumentare i thread non elimina questo vincolo globale.
Le [tabelle ufficiali del browser gnomAD](https://gnomad.broadinstitute.org/news/2024-08-release-gnomad-browser-tables/)
sono disponibili in bulk e consolidano frequenze exome, genome e joint: sono
una possibile base per un provider locale. La scelta dei campi richiede verifica
di FAF95, flag, popolazioni e dati all-sites/AN necessari a valutare l'assenza;
una variante non trovata non equivale automaticamente a PM2.

Inoltre `gnomad_frequency._store_many` conserva ancora il payload JSON completo
non compresso. Questo archivio è distinto dal nuovo archivio immutabile ACMG:
ottimizzare gli snapshot non ottimizza automaticamente la cache delle frequenze.

### Preparazione automatica e consultazione

- `acmg_automatic_store.prepare_run` visita le coppie campione-variante e può
  espanderle in diversi contesti gene/malattia/ereditarietà. Worker e lavori in
  volo sono limitati, ma ciò non rende economico elaborare 500 milioni di coppie.
- La query del prossimo lotto usa DISTINCT e ORDER BY dopo join delle chiamate.
  Il cursore non garantisce da solo una scansione indicizzata del prossimo lotto.
  Il benchmark registra EXPLAIN QUERY PLAN e misura inizio, metà e fine.
- `acmg_automatic_store.batch_summaries` legge ancora `SELECT *` e decodifica
  snapshot e risultato completi. Le heads compatte già implementate riguardano
  le schede salvate manualmente; non l'intero percorso automatico/PVS1.
- `query._list_variants`, con l'ordinamento predefinito `priority`, alla prima
  richiesta senza cache elimina il LIMIT SQL, usa `fetchall`, acquisisce i
  contesti e calcola tutti i risultati filtrati, poi ritaglia la pagina.
  Milioni di varianti possono quindi produrre un picco di memoria e una lunga
  prima apertura. La cache degli ordinamenti ha quattro voci e non risolve il
  primo caricamento né l'alternanza fra 100 campioni.

## Interventi necessari prima di estendere tutti i criteri

1. **Frequenze locali in bulk.** Provider per release/build con chiave allele
   normalizzato, dati Joint/popolazioni/FAF95 e qualità necessari ai criteri;
   letture in batch e scansioni ordinate per cromosoma. API per consultazioni
   mirate e integrazioni. Conservare provenienza/versioni e l'evidenza richiesta
   dall'audit senza copiare il JSON del browser per ogni osservazione.
2. **Calcolo condiviso per contesto biologico.** Separare ciò che dipende da
   allele/trascritto/gene/malattia/modalità/versioni da ciò che dipende dal
   campione: genotipo, fase, segregazione e dati clinici. Riutilizzare soltanto
   risultati con tutte le dipendenze coincidenti. Applicare criteri costosi ai
   contesti pertinenti, preservando le osservazioni e le eccezioni previste dalle
   specifiche; evitare soglie di frequenza universali per eliminare varianti.
3. **Coda persistente indicizzata.** Costruire l'insieme dei lavori una volta,
   riprendere per chiave ordinata, invalidare incrementalmente le dipendenze e
   scrivere in batch. Non usare il salvataggio interattivo delle schede come
   interfaccia per centinaia di milioni di lavori. Il benchmark include una
   worklist sperimentale soltanto nel database temporaneo, con verifica che
   restituisca gli stessi lotti della query attuale.
4. **Priorità e riepiloghi materializzati.** Memorizzare risultato/versioni e
   ordinamento prima di aprire la tabella; paginare e filtrare nel database.
   Estendere le heads compatte e la condivisione delle evidenze al percorso
   automatico/PVS1. Aprire lo snapshot completo solo nel dettaglio/audit.
5. **Validazione sulla scala reale.** Provare una copia di coorte rappresentativa
   con alleli distinti, annotazioni e contesti reali; verificare riavvio,
   aggiornamento fonti, memoria, concorrenza e backup. Obiettivi iniziali proposti:
   pagina completa da 50 righe p95 ≤300 ms lato server su risultati preparati,
   nessuna richiesta esterna necessaria a sfogliare, memoria limitata dal batch
   anche al crescere della coorte. Durata dell'elaborazione totale da fissare
   dopo aver misurato candidati e costo dei singoli valutatori.

Non emerge ancora un motivo per sostituire SQLite nel suo complesso: occorre
prima correggere scansioni, duplicazioni e materializzazioni. Partizionamento e
formati colonnari vanno valutati sul grande indice delle osservazioni; l'archivio
delle interpretazioni selezionate può avere esigenze diverse.

BAM/CRAM/FASTQ, VCF/gVCF, database di annotazioni, riferimenti, ulteriori criteri,
backup e spazio temporaneo di migrazione sono esclusi da questi conteggi ACMG.
