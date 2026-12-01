# Frequenze alleliche nella sindrome di Lynch

Implementazione dei soli criteri **BA1, BS1 e PM2** delle specifiche pubblicate
InSiGHT VCEP v2.0, acquisite il 17 novembre 2026. Non implementa l'intero VCEP
(PVS1 specifico MMR, IHC/MSI, saggi funzionali, segregazione o regole di combinazione).

## Fonti e versione

| Gene | CSpec pubblicato | Fenotipo esatto | BA1, FAF95 ≥ | BS1 Strong, FAF95 | PM2 Supporting, AF |
| --- | --- | --- | --- | --- | --- |
| MLH1 / HGNC:7127 | [GN115 v2.0](https://cspec.genome.network/cspec/ui/svi/doc/GN115?version=2.0) | MONDO:0012249 | 0,001 (0,1%) | ≥0,0001 e <0,001 | <0,00002 |
| MSH2 / HGNC:7325 | [GN137 v2.0](https://cspec.genome.network/cspec/ui/svi/doc/GN137?version=2.0) | MONDO:0007356 | 0,001 (0,1%) | ≥0,0001 e <0,001 | <0,00002 |
| MSH6 / HGNC:7329 | [GN138 v2.0](https://cspec.genome.network/cspec/ui/svi/doc/GN138?version=2.0) | MONDO:0005835 | 0,0022 (0,22%) | ≥0,00022 e <0,0022 | <0,00002 |
| PMS2 / HGNC:9122 | [GN139 v2.0](https://cspec.genome.network/cspec/ui/svi/doc/GN139?version=2.0) | MONDO:0013699 | 0,0028 (0,28%) | ≥0,00028 e <0,0028 | <0,00002 |

I quattro profili riguardano l'ereditarietà autosomica dominante. PM2 ammette
l'assenza verificata in gnomAD v4 oppure AF osservata strettamente inferiore
a 1/50.000. Per il ramo di assenza HELPER verifica l'allele esatto e la
copertura delle basi interessate in almeno un dataset.

Gli storici ufficiali `/GN115/versions`, `/GN137/versions`, `/GN138/versions`,
`/GN139/versions` indicano la pubblicazione della 2.0 il **5 marzo 2026**.
Il JSON corrente è stato riaperto ed è in stato `Approved For Release`:
il catalogo generale conserva questo stato senza modificarlo. I quattro nuovi
profili derivano invece dalle pagine **pubblicate e versionate**, verificate
contro il rispettivo storico, DOI, contesto e testo esatto dei tre criteri.
L'interfaccia mostra la fonte pubblicata effettivamente utilizzata.

`acmg_population_lynch.json` conserva estratti testuali, SHA256 dei documenti e
degli storici, digest delle fonti e profili. Le otto pagine originali sono
archiviate compresse in `tests/fixtures/acmg_population/lynch_cspec/`.
La ricostruzione offline usa `scripts/import_acmg_population_lynch.py`;
un testo, DOI o dato di pubblicazione diverso blocca l'importazione e richiede
revisione. Nessuna lettura HTML o richiesta CSpec durante la classificazione.

## Verifica delle varianti fondatrici

Le quattro specifiche richiedono, sia per BA1 sia per BS1, di escludere che
l'allele sia una **variante patogenetica fondatrice**. L'assenza di un'annotazione
ClinVar o una bassa frequenza in un gruppo fondatore non dimostrano l'esclusione.

Nel pannello delle frequenze si può salvare una verifica con:

- esito: da verificare / esclusa come variante patogenetica fondatrice /
  variante patogenetica fondatrice;
- fonte consultata e motivazione, obbligatorie per gli ultimi due esiti.

Se manca la verifica e la soglia benigna è superata, il criterio resta
**non valutabile** e mostra soglia e valore. Con esito fondatrice BA1 e BS1
sono **esclusi**. La verifica non sostituisce i controlli di qualità o di frequenza.
PM2 segue la propria regola e non dipende da questo requisito dei criteri benigni.

La verifica è una dichiarazione esplicita del curatore, non un controllo
automatico della letteratura. È legata ad assembly, coordinate, alleli, gene,
fenotipo, ereditarietà e digest della specifica pubblicata; non viene estesa
agli altri alleli del gene. Viene riutilizzata tra campioni e analisi, senza
includere i loro identificativi nella chiave. Una nuova specifica richiede una
nuova verifica. `Da verificare` revoca l'esito precedente conservandolo
nello storico.

Persistenza nella tabella indicizzata `population_founder_reviews` del database
condiviso delle soglie (`HELPER_ACMG_POPULATION_PREFERENCES_DB`, stesso backup).
Revisioni concorrenti obsolete sono rifiutate. Il salvataggio della verifica
ricalcola gli esiti, ma non salva la classificazione del paziente.
Una classificazione salvata conserva fonte, motivazione e revisione; se la
verifica cambia, la classificazione viene segnalata da riesaminare e un vecchio
esito non può essere risalvato come corrente.

API: `POST /api/acmg-calculator/classification/population/founder/save`, con
selezione verificata del contesto e campi `state`, `review_reference`,
`review_note`, `expected_revision`, `profile_digest`. La chiave di persistenza
è derivata sul server; evidenze o chiavi inviate arbitrariamente non sono usate.

## Dati e prestazioni

BA1/BS1 usano FAF95 Grpmax Joint, anche mediante la ricostruzione Poisson già
implementata quando mancante e ricostruibile. Il requisito fondatore rimane
attivo anche con FAF95 ricostruita.

Il testo PM2 pubblicato indica AF <0,00002 in gnomAD v4 senza specificare
totale o massima sottopopolazione. Dal 2026-11-25 si applica la policy locale
HELPER richiesta dall'utente: massima AF totale tra esomi, genomi e Joint
valutabili, conservando AC/AN della fonte selezionata senza sommarli.
Le sottopopolazioni oltre soglia sono warning non bloccanti, con nome, dataset,
AF e AC/AN nel criterio e nel report. Nel grafico il superamento di soglia è
indicato dalla posizione e dal colore del puntino, senza triangolo di qualità. I conteggi totali
mancanti o incoerenti restano non valutabili; Joint non maschera una componente
non valutabile. Questa scelta è dichiarata locale nei parametri e nel risultato,
senza attribuirla al VCEP. Le prescrizioni esplicite degli altri VCEP sono conservate.

Dal 2026-11-25 è rimosso il controllo aggiuntivo HELPER AN≥2000: InSiGHT non
prescrive questo minimo. La configurazione mantiene `minimum_an: 1` come solo
requisito tecnico di un denominatore positivo; AN piccolo non genera da solo
blocchi o warning. Restano obbligatori conteggi AC/AN/AF validi e coerenti e
controlli di qualità della fonte. AC=0 richiede anche AN all-sites, fonte e valutabilità del sito/allele:
una risposta gnomAD nulla non è assenza dimostrata. Si conservano i controlli
di coerenza dei dati, flag e concordanza degli altri dataset. Dal 2026-11-25,
AS_VQSR, VQSR, RF, AC0 e InbreedingCoeff sono avvisi secondo la policy locale
richiesta dall'utente, con triangolo nel grafico e nel criterio: non si attribuisce
questa scelta al VCEP e non si modifica il FILTER originale. PMS2 non viene esentato dai
controlli tecnici per la complessità dei suoi pseudogeni.

I profili sono indicizzati una volta per revisione dei file. Le letture delle
verifiche sono indicizzate e in cache limitata; non creano database. La cache
gnomAD della richiesta è condivisa tra contesti dello stesso allele. Salvare
una verifica aggiorna le viste delle frequenze senza invalidare il calcolo
molecolare PVS1 e senza richieste di rete. Nessuna scansione delle varianti
patogenetiche del gene durante l'apertura di una variante.

## Limiti e verifiche

Si applicano solo i quattro abbinamenti gene–fenotipo–ereditarietà espliciti.
Non si assegnano automaticamente a tutti i geni il fenotipo generico Lynch.
EPCAM, delezioni strutturali e CMMRD recessiva non ricevono queste regole;
per gli altri contesti si cerca la specifica pertinente. Le soglie
personalizzate si applicano ai contesti senza una specifica VCEP pertinente.

I test coprono fonti pubblicate riproducibili offline, soglie e bande esatte,
controllo fondatore, persistenza/storico/conflitti, API, audit e obsolescenza
delle classificazioni, refresh automatico, riuso delle cache e flusso browser.
I conteggi allelici usati nei test sono **sintetici**: non costituiscono una
validazione clinica con una serie indipendente di varianti Lynch reali.
