# Direzione di prodotto: piattaforma di interpretazione genomica

13 novembre 2026. Proposta di architettura e percorso di sviluppo conseguente
all'obiettivo dell'utente: un prodotto nella categoria di eVai / VarSome.
Il documento non modifica runtime, database o modalità di distribuzione attuali.
Scelta dell'utente per la prima versione commerciale: **servizio cloud per più
laboratori**. Il target è quindi una piattaforma SaaS con organizzazioni isolate
e infrastruttura di riferimento condivisa. Provider, regione, capacità iniziale
e perimetro funzionale restano da definire; le proposte sotto non costituiscono
un'implementazione della piattaforma.

## Decisione di distribuzione

- Ogni laboratorio è un'organizzazione con propri utenti, casi, campioni,
  configurazioni, revisioni e autorizzazioni. La proprietà dell'organizzazione
  è obbligatoria nei dati privati e nei lavori; non è ricavata da una scelta
  del browser o da un percorso di file fornito dal client.
- Le fonti pubbliche approvate, incluse le release gnomAD, sono condivise per
  distribuzione/regione. L'accesso ai dati di un laboratorio non viene ottenuto
  attraverso riferimenti o cache di un altro laboratorio.
- API e worker possono essere aumentati separatamente. Assegnazione dei lavori,
  quote e pianificazione devono evitare che un'importazione massiva di un
  laboratorio monopolizzi il servizio per gli altri.
- La proposta di persistenza è PostgreSQL per i dati applicativi e il
  coordinamento, storage a oggetti per file/evidenze e indici/cache vicini ai
  worker per le letture intensive. Lo schema definitivo e i backend devono
  ancora essere implementati e verificati.
- I riferimenti dei dataset usano ID di release e manifest. Percorsi locali e
  indirizzi dello storage sono configurazione del servizio, indipendente dai
  dati clinici e dalle regole ACMG.

## Risultato da offrire

Una prima versione proposta permette a un laboratorio di importare un VCF
germinale, definire caso/fenotipo e relazioni familiari, filtrare e prioritizzare
varianti, esaminare le evidenze dei criteri ACMG, registrare la revisione umana e
produrre un risultato tracciabile. Ogni risultato identifica fonti, versioni,
contesto clinico, autore e motivazione delle modifiche.

Ambito iniziale proposto: SNV e piccoli indel, casi singoli e trii, con copertura
esplicita e validata dei criteri implementati. Il target completo di criteri,
tipologie di variante e analisi sarà definito per successive versioni di prodotto.
Le funzioni iniziali del repository e i benchmark sintetici non costituiscono
validazione clinica di una piattaforma commerciale.

Come riferimenti funzionali pubblici, eVai descrive interpretazione specifica
per malattia, priorità fenotipica e integrazioni API; VarSome Clinical descrive
classificazione trasparente, confronti familiari, workflow e analisi per
organizzazione. Questi riferimenti indicano la categoria di prodotto, non
descrivono la loro architettura interna e non implicano equivalenza del nostro
motore.

Fonti: [eVai](https://engenome.com/evai),
[VarSome Clinical](https://landing.varsome.com/varsome-clinical),
[Variant Explorer per organizzazione](https://docs.varsome.com/en/variant-explorer).

## Confini dei dati

| Ambito | Contenuto | Regola di condivisione proposta |
| --- | --- | --- |
| Fonti biologiche di riferimento | gnomAD, ClinVar e altre fonti autorizzate, normalizzazione degli alleli, trascritti | Condivise per distribuzione/regione e release, nel rispetto dei termini della singola fonte |
| Specifiche pubbliche | Profili VCEP verificati e versionati | Condivisione solo di specifiche pubbliche approvate |
| Organizzazione | Utenti, ruoli, pannelli/configurazioni e politiche personalizzate, curazione e frequenze interne | Accesso limitato al laboratorio e alle sue autorizzazioni |
| Caso e campione | VCF, genotipo, fenotipo, pedigree, dati clinici, selezioni del revisore | Proprietà e autorizzazioni dell'organizzazione |
| Valutazione e revisione | Criteri, forza, motivazione, evidenze, firme delle dipendenze, autore e storia | Revisioni cliniche persistenti e accesso del laboratorio |

Le evidenze pubbliche condivise contengono solo campi esplicitamente consentiti.
La presenza di una variante nei pazienti e le classificazioni interne di un
laboratorio restano dati del laboratorio. Un profilo personalizzato non diventa
pubblico perché i suoi valori riguardano un gene noto.

Il riuso dei risultati deve distinguere fatti pubblici e decisioni cliniche.
Un calcolo è riutilizzabile solo se coincidono tutti gli input pertinenti:
allele normalizzato, build, trascritto, gene, malattia, modalità ereditaria,
versioni di motore/fonti e profilo applicato. Quando dipende da genotipo, fase,
segregazione, fenotipo o configurazione privata, il contesto include tali
dipendenze e il perimetro dell'organizzazione.

## Componenti logici

```mermaid
flowchart LR
    UI[Interfaccia del laboratorio] --> API[API con identità e autorizzazioni]
    API --> CASES[Casi, campioni e revisioni per organizzazione]
    API --> JOBS[Lavori persistenti e quote]
    JOBS --> WORKERS[Worker di annotazione e interpretazione]
    WORKERS --> FACTS[Fonti biologiche condivise per release]
    WORKERS --> CASES
    WORKERS --> OBJECTS[File ed evidenze versionate]
    API --> OBJECTS
```

Questi sono confini del sistema, non un obbligo di distribuire subito ogni
componente come un microservizio. Un'applicazione modulare con API, worker e
storage separati può essere distribuita inizialmente su infrastruttura ridotta.

### Catalogo delle fonti e gnomAD bulk

Il catalogo deve identificare ogni release attraverso un ID logico e un manifest
con fonte, build, versione dello schema/adattatore, checksum, completezza dei
campi e stato di validazione. I riferimenti nelle valutazioni utilizzano questo
ID e i dati d'audit; il percorso fisico rimane configurazione di distribuzione.
La pubblicazione di una nuova release è atomica dopo il confronto dei dati;
quelle usate nelle revisioni precedenti mantengono la ricostruibilità.

Il provider delle frequenze espone un contratto di lettura in batch. Può leggere
un indice sul disco di un server locale, sul volume di un worker cloud o dietro
un servizio interno. GnomAD viene condiviso per distribuzione o regione; la
moltiplicazione dei laboratori non richiede una copia completa per ciascuno.
Le cache dei worker sono limitate e ricostruibili. L'uso dello storage a oggetti
richiede accessi per blocchi/partizioni adeguati al formato.

L'archivio bulk deve preservare FAF95 ufficiale e relativa popolazione, AC/AN/AF,
flag e distinzione Joint/exome/genome. Valutabilità e dati all-sites richiedono
risorse e verifica dedicate. La selezione degli artefatti compatibili con la
release attuale è ancora da effettuare.

### Organizzazioni e accessi

Il modello deve identificare l'organizzazione proprietaria e applicare
l'autorizzazione a query, file, lavori, esportazioni e cache private. La verifica
avviene lato server. Le identità sono distinte dalle credenziali di accesso allo
storage. I ruoli proposti distinguono amministrazione del laboratorio, analisi,
revisione e approvazione; le capacità effettive vanno definite nel workflow.

Per una distribuzione condivisa, PostgreSQL è un backend proposto per metadati
clinici, utenti, revisioni e coordinamento. L'isolamento fra organizzazioni deve
essere verificato con test di accesso negativo e non dipendere da filtri della UI.

### Lavori e costi

La coda di prodotto richiede consegna con identificativi idempotenti, assegnazione
temporanea dei lavori, recupero dei worker interrotti, retry controllati e quote
per organizzazione. I checkpoint devono limitare il lavoro ripetuto. Costi e tempi
si misurano per campione, allele distinto e contesto valutato, includendo fonti,
I/O e storage; il throughput della sola coda non misura l'analisi completa.

La coda SQLite appena implementata è utilizzabile su un singolo host ed è una
base per queste semantiche. Un backend con coordinamento tra host richiede una
migrazione esplicita di schema, claim e rilevamento delle modifiche agli input;
un cambio di percorso non realizza tale migrazione.

### Evidenze e revisione

Separare risultati automatici ricostruibili, revisioni del laboratorio e
approvazioni. Ogni criterio deve dichiarare applicabilità, forza, dati usati,
versione e motivo di attivazione/mancata valutabilità. Una rivalutazione pubblica
un nuovo risultato confrontabile; le decisioni storiche restano consultabili.
Audit e attribuzione dell'autore devono coprire anche accessi, modifiche dei
profili e passaggi del workflow pertinenti al prodotto.

Licenze delle fonti, destinazione d'uso e percorso di validazione/qualità devono
essere definiti per il prodotto scelto. In questa fase non sono state verificate
licenze commerciali delle singole integrazioni né determinati obblighi o una
classificazione regolatoria della futura piattaforma.

## Stato attuale e parti da evolvere

| Area | Base attuale | Passo verso il prodotto |
| --- | --- | --- |
| API e interfaccia | Applicazione web Helper Next | Identità, organizzazioni, workflow e API stabili |
| Interpretazione | PVS1 e componenti iniziali per BA1/BS1/PM2 con profili e dipendenze | Copertura dichiarata, specifiche verificate e validazione per criterio |
| Evidenze | Oggetti pubblici immutabili condivisi, revisioni della run | Separazione esplicita pubblico/organizzazione/caso e attribuzione degli utenti |
| Coda | Persistenza, ripresa e invalidazione degli input sul singolo host | Backend con assegnazione fra host, quote e operazioni osservabili |
| Frequenze | API e cache progressiva | Catalogo per release e provider bulk verificato |
| Consultazione | Heads manuali compatte; priorità iniziali e riepiloghi automatici da ottimizzare | Query indicizzate su risultati preparati e isolamento delle organizzazioni |

## Sequenza proposta e verifiche di avanzamento

1. **Definire il primo utilizzo di prodotto nel cloud condiviso.** Laboratori e
   utenti destinatari, input e output, ambito di varianti e criteri, volumi per
   laboratorio e numero di analisi/utenti contemporanei.
   Risultato: specifica verificabile di un caso completo di interpretazione.
2. **Fissare contratti di dati, fonti e organizzazioni.** ID logici, proprietà,
   versioni, invalidazione e separazione di calcolo e persistenza.
   Risultato: modello di dati e API su cui implementare bulk e nuovi criteri.
3. **Implementare e misurare il provider gnomAD bulk.** Campione di confronto con
   API comprendente indel, X, dati filtrati e assenza; tempi di importazione,
   consultazione, spazio operativo e temporaneo. Pubblicare una release locale
   soltanto dopo la verifica della corrispondenza dei campi.
4. **Completare un flusso per laboratorio.** Importazione, filtri/ordinamenti
   materializzati, evidenze spiegate, revisione e output, con isolamento verificato
   dove la distribuzione è condivisa.
5. **Estendere ACMG per incrementi validati.** Copertura delle specifiche, casi
   di riferimento, gestione dei conflitti e comportamento quando mancano dati.
6. **Validare il servizio su casi e carichi rappresentativi.** Durata e costo
   per caso, letture complete p95, concorrenza tra organizzazioni, ripresa,
   ripristino e confronto tra versioni. I 100 WGS sono uno scenario iniziale
   di capacità; gli utenti concorrenti sono un'altra dimensione da misurare.

Questa sequenza mantiene gnomAD bulk come prossimo intervento operativo, con
contratti compatibili con la piattaforma futura. L'implementazione di tutti i
criteri procede insieme alla loro validazione e al flusso di revisione.
