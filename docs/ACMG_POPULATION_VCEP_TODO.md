# TODO VCEP: criteri di frequenza BA1 / BS1 / PM2

Inventario generato dai file installati, aggiornato al **20 novembre 2026**. Ambito: soli criteri di frequenza, non l'intero VCEP.
Tutti i 130 ruleset/127 documenti CSpec sono stati ricontrollati nelle fonti ufficiali il 18–19/11/2026: contenuti di frequenza invariati. Le versioni pubblicate dei documenti riaperti sono verificate con HTML, storico, data e DOI; non viene forzato lo stato Released del JSON.

**153 profili eseguibili**, 130 ruleset da 127 documenti. Stato per ruleset: installed: 127; model: 3.

Una riga `[x]` indica che esiste almeno un profilo installato per quel ruleset: non certifica ogni contesto, via alternativa o validazione clinica.

## Ordine di lavoro

- [x] Inventario completo con fonti, versioni, priorità e impedimenti.
- [x] Prima tranche: ADA, DCLRE1C, IL7R, JAK3, RAG1, RAG2; PAH; GP1BA, GP1BB, GP9; CYP1B1.
- [x] Cardiomiopatie: MYBPC3, TNNI3, TNNT2, TPM1, ACTC1, MYL2, MYL3; otto contesti AD (TNNT2 HCM/DCM), soglie proprie, upper CI e AC/AN verificati nelle rispettive fonti.
- [x] Oncologia: TP53, APC, CDH1; conteggi globali/condizionali, CI 99,99%, controlli di subset e copertura.
- [x] LDLR, MYOC, ipoacusia AD/AR, CTLA4 e tutti gli altri ruleset nucleari traducibili: ricette esplicite e condizioni della fonte.
- [x] Profili semidominanti GCK/FOXN1 e percorsi X-linked con conteggi per sesso espliciti; mai usare AF totale per una soglia sui maschi.
- [x] Versioni pubblicate DICER1, MECP2, KCNQ1, SERPINC1, VWF AD/AR: HTML e storico verificati senza modificare lo stato del catalogo.
- [x] Copertura del sito per SNV: collegati i dati esomici v4 e genomici v3 già in cache alle condizioni Joint di PM2 (DICER1, ATM, PALB2, HBB/HBA2); entrambi i componenti devono superare la soglia, con versioni distinte visibili nella scheda e nell'audit. Nessuna media Joint o AN ricostruiti.
- [x] APC/BRCA1/BRCA2: acquisizione non-cancer dedicata, cache per allele/cohort/release, proiezione NCBI verificata e conteggi esomici/genomici separati. APC PM2 inclusivo <=0.000003 per AC>1, come nella fonte.
- [x] BRCA PM2: due ricerche alleliche complete e coperture regionali indipendenti >=25 per SNV; niente AC/AN inventati. La copertura API del cohort totale richiede verifica documentata dell'applicabilità al subset non-cancer (Appendix G).
- [ ] Copertura misurata direttamente nel subset non-cancer e all-sites AN/valutabilità indipendente per l'assenza APC: la copertura del cohort totale non è etichettata come dato del subset; APC assente resta non valutabile senza denominatore.
- [ ] Copertura dell'intero allele per indel e prova indipendente di valutabilità/assenza: la copertura del sito SNV non le sostituisce.
- [ ] Dati aggiuntivi: copertura genica e per sesso quando assenti; le regole dipendenti rimangono non valutabili.
- [ ] Modelli dedicati mitocondriale e somatico/mosaico (GN015/GN018), separati dal motore nucleare germinale.
- [ ] Chiarimenti delle discrepanze nella fonte (BS1 GN023, DDX41 PM2, soglie TCF4/CDKL5/SCN/KCNQ1/PDHA1/ETHE1); non risolte scegliendo numeri arbitrari.
- [ ] Estendere la validazione con varianti reali indipendenti per ciascun profilo; i test sintetici non costituiscono validazione clinica.

## Regole per ciascun nuovo profilo

- [ ] Verificare stato pubblicato, versione, contesto esatto e testo integrale BA1/BS1/PM2.
- [ ] Fissare digest e trascrizione esplicita di metrica, confronto, conteggi, genotipi ed eccezioni.
- [ ] Documentare separatamente i controlli conservativi HELPER e le vie non automatizzate.
- [ ] Verificare confini, dati mancanti, discordanti, override locali, audit e riuso del calcolo PVS1.
- [ ] Compilare i profili e aggiornare questo inventario. Il runtime usa soltanto indice/cache locali, senza importazioni di rete.

## Inventario completo

| Stato | Priorità | Fonte / ruleset | Geni | Copertura o lavoro necessario |
| --- | --- | --- | --- | --- |
| [ ] Modello dedicato | modello | [GN001 v1.0.0](https://cspec.genome.network/cspec/ui/svi/doc/GN001?version=1.0.0) · `135641113` | — | Documento generale ACMG, non un VCEP gene-specifico; coperto dalle politiche generali/locali. |
| [x] Profilo installato | attivo | [GN002 v2.0](https://cspec.genome.network/cspec/ui/svi/doc/GN002?version=2.0) · `135640453` | MYH7 | 2 contesti; BA1, BS1, PM2. |
| [x] Profilo installato | attivo | [GN003 v3.2](https://cspec.genome.network/cspec/ui/svi/doc/GN003?version=3.2) · `135640513` | PTEN | 1 contesti; BA1, BS1, PM2. |
| [x] Profilo installato | attivo | [GN005 v2.0](https://cspec.genome.network/cspec/ui/svi/doc/GN005?version=2.0) · `135640633` | CDH23, COCH, GJB2, KCNQ4, MYO6, MYO7A, SLC26A4, TECTA, USH2A | 13 contesti; BA1, BS1, PM2. Condizioni: verifica documentata delle condizioni/eccezioni alleliche; mappatura ereditarietà con fonte esplicita. |
| [x] Profilo installato | attivo | [GN006 v2.1](https://cspec.genome.network/cspec/ui/svi/doc/GN006?version=2.1) · `135640693` | PAH | 1 contesti; BA1, BS1, PM2. Prima tranche verificata il 18/11/2026; vie extra/validazione clinica restano separate. |
| [x] Profilo installato | attivo | [GN007 v3.1](https://cspec.genome.network/cspec/ui/svi/doc/GN007?version=3.1) · `135640753` | CDH1 | 1 contesti; BA1, BS1, PM2. Condizioni: copertura richiesta dalla fonte; mappatura ereditarietà con fonte esplicita. |
| [x] Profilo installato | attivo | [GN008 v3.1](https://cspec.genome.network/cspec/ui/svi/doc/GN008?version=3.1) · `135640813` | RUNX1 | 1 contesti; BA1, BS1, PM2. Condizioni: verifica documentata delle condizioni/eccezioni alleliche; copertura richiesta dalla fonte. |
| [x] Profilo installato | attivo | [GN009 v2.4](https://cspec.genome.network/cspec/ui/svi/doc/GN009?version=2.4) · `135640873` | TP53 | 1 contesti; BA1, BS1, PM2. Condizioni: verifica documentata delle condizioni/eccezioni alleliche. |
| [x] Profilo installato | attivo | [GN010 v2.0](https://cspec.genome.network/cspec/ui/svi/doc/GN010?version=2.0) · `135640933` | GAA | 1 contesti; BA1, BS1, PM2. Condizioni: mappatura ereditarietà con fonte esplicita. |
| [x] Profilo installato | attivo | [GN011 v2.1](https://cspec.genome.network/cspec/ui/svi/doc/GN011?version=2.1) · `135640993` | ITGA2B, ITGB3 | 2 contesti; BA1, BS1, PM2. Condizioni: mappatura ereditarietà con fonte esplicita. |
| [x] Profilo installato | attivo | [GN012 v2.0](https://cspec.genome.network/cspec/ui/svi/doc/GN012?version=2.0) · `135641053` | RYR1 | 1 contesti; BA1, BS1. Criteri sospesi/non applicabili: PM2. Condizioni: mappatura ereditarietà con fonte esplicita. |
| [x] Profilo installato | attivo | [GN013 v1.2](https://cspec.genome.network/cspec/ui/svi/doc/GN013?version=1.2) · `135640393` | LDLR | 1 contesti; BA1, BS1, PM2. Condizioni: mappatura ereditarietà con fonte esplicita. |
| [x] Profilo installato | attivo | [GN014 v1.0](https://cspec.genome.network/cspec/ui/svi/doc/GN014?version=1.0) · `135641173` | SLC19A3 | 1 contesti; BA1, BS1, PM2. Condizioni: mappatura ereditarietà con fonte esplicita. |
| [x] Profilo installato | attivo | [GN014 v1.0](https://cspec.genome.network/cspec/ui/svi/doc/GN014?version=1.0) · `135641174` | PDHA1 | 1 contesti; BA1, PM2. Criteri sospesi/non applicabili: BS1. Condizioni: mappatura ereditarietà con fonte esplicita. |
| [x] Profilo installato | attivo | [GN014 v1.0](https://cspec.genome.network/cspec/ui/svi/doc/GN014?version=1.0) · `135641175` | POLG | 1 contesti; BA1, BS1, PM2. Condizioni: mappatura ereditarietà con fonte esplicita. |
| [x] Profilo installato | attivo | [GN014 v1.0](https://cspec.genome.network/cspec/ui/svi/doc/GN014?version=1.0) · `135641176` | ETHE1 | 1 contesti; PM2. Criteri sospesi/non applicabili: BA1, BS1. Condizioni: mappatura ereditarietà con fonte esplicita. |
| [ ] Modello dedicato | modello | [GN015 v1.0](https://cspec.genome.network/cspec/ui/svi/doc/GN015?version=1.0) · `135641398` | — | VCEP mitocondriale: richiede eteroplasmia, aplogruppi e modello mtDNA; non convertibile in soglie nucleari. |
| [x] Profilo installato | attivo | [GN017 v3.1](https://cspec.genome.network/cspec/ui/svi/doc/GN017?version=3.1) · `467903870` | HNF1A | 1 contesti; BA1, BS1, PM2. |
| [ ] Modello dedicato | modello | [GN018 v1.1](https://cspec.genome.network/cspec/ui/svi/doc/GN018?version=1.1) · `467907154` | AKT3, MTOR, PIK3CA, PIK3R2 | VCEP somatico/mosaico AKT3/MTOR/PIK3CA/PIK3R2: servono tessuto e VAF; ereditarietà assente e testo PM2 ambiguo (≥1). Nessuna inferenza AD. |
| [x] Profilo installato | attivo | [GN019 v2.1](https://cspec.genome.network/cspec/ui/svi/doc/GN019?version=2.1) · `635003681` | MYOC | 1 contesti; BA1, BS1, PM2. Condizioni: verifica documentata delle condizioni/eccezioni alleliche. |
| [x] Profilo installato | attivo | [GN020 v1.6](https://cspec.genome.network/cspec/ui/svi/doc/GN020?version=1.6) · `639508987` | ATM | 3 contesti; BA1, BS1, PM2. Criteri sospesi/non applicabili: BA1, BS1. Condizioni: copertura richiesta dalla fonte. |
| [x] Profilo installato | attivo | [GN021 v2.2](https://cspec.genome.network/cspec/ui/svi/doc/GN021?version=2.2) · `639509377` | ACADVL | 1 contesti; BA1, BS1, PM2. |
| [x] Profilo installato | attivo | [GN022 v1.0](https://cspec.genome.network/cspec/ui/svi/doc/GN022?version=1.0) · `643243099` | FBN1 | 1 contesti; BA1, BS1, PM2. Condizioni: mappatura ereditarietà con fonte esplicita. |
| [x] Profilo installato | attivo | [GN023 v1.0](https://cspec.genome.network/cspec/ui/svi/doc/GN023?version=1.0) · `643243100` | MYO15A, OTOF | 2 contesti; BA1, BS1, PM2. Condizioni: verifica documentata delle condizioni/eccezioni alleliche. |
| [x] Profilo installato | attivo | [GN024 v1.4](https://cspec.genome.network/cspec/ui/svi/doc/GN024?version=1.4) · `643243101` | DICER1 | 1 contesti; BA1, BS1, PM2. Condizioni: copertura richiesta dalla fonte; versione HTML pubblicata verificata separatamente dal JSON riaperto. |
| [x] Profilo installato | attivo | [GN025 v2.0](https://cspec.genome.network/cspec/ui/svi/doc/GN025?version=2.0) · `643243102` | GATM | 1 contesti; BA1, BS1, PM2. |
| [x] Profilo installato | attivo | [GN026 v2.0](https://cspec.genome.network/cspec/ui/svi/doc/GN026?version=2.0) · `643243103` | GAMT | 1 contesti; BA1, BS1, PM2. Condizioni: mappatura ereditarietà con fonte esplicita. |
| [x] Profilo installato | attivo | [GN027 v2.1](https://cspec.genome.network/cspec/ui/svi/doc/GN027?version=2.1) · `643243104` | SLC6A8 | 1 contesti; BA1, BS1, PM2. |
| [x] Profilo installato | attivo | [GN032 v6.0](https://cspec.genome.network/cspec/ui/svi/doc/GN032?version=6.0) · `643243109` | TCF4 | 1 contesti; BS1, PM2. Criteri sospesi/non applicabili: BA1. |
| [x] Profilo installato | attivo | [GN033 v6.0](https://cspec.genome.network/cspec/ui/svi/doc/GN033?version=6.0) · `643243110` | SLC9A6 | 1 contesti; BA1, BS1, PM2. |
| [x] Profilo installato | attivo | [GN034 v6.0](https://cspec.genome.network/cspec/ui/svi/doc/GN034?version=6.0) · `643243111` | CDKL5 | 1 contesti; PM2. Criteri sospesi/non applicabili: BA1, BS1. |
| [x] Profilo installato | attivo | [GN035 v6.0](https://cspec.genome.network/cspec/ui/svi/doc/GN035?version=6.0) · `643243112` | FOXG1 | 1 contesti; BA1, BS1, PM2. |
| [x] Profilo installato | attivo | [GN036 v6.0](https://cspec.genome.network/cspec/ui/svi/doc/GN036?version=6.0) · `643243113` | MECP2 | 1 contesti; BA1, BS1, PM2. Condizioni: versione HTML pubblicata verificata separatamente dal JSON riaperto. |
| [x] Profilo installato | attivo | [GN037 v7.0](https://cspec.genome.network/cspec/ui/svi/doc/GN037?version=7.0) · `643243114` | UBE3A | 1 contesti; BA1, BS1, PM2. |
| [x] Profilo installato | attivo | [GN038 v2.3](https://cspec.genome.network/cspec/ui/svi/doc/GN038?version=2.3) · `643243115` | SHOC2 | 1 contesti; BA1, BS1, PM2. |
| [x] Profilo installato | attivo | [GN039 v2.3](https://cspec.genome.network/cspec/ui/svi/doc/GN039?version=2.3) · `643243116` | NRAS | 1 contesti; BA1, BS1, PM2. |
| [x] Profilo installato | attivo | [GN040 v2.3](https://cspec.genome.network/cspec/ui/svi/doc/GN040?version=2.3) · `643243117` | RAF1 | 1 contesti; BA1, BS1, PM2. |
| [x] Profilo installato | attivo | [GN041 v2.3](https://cspec.genome.network/cspec/ui/svi/doc/GN041?version=2.3) · `643243118` | SOS1 | 1 contesti; BA1, BS1, PM2. |
| [x] Profilo installato | attivo | [GN042 v2.3](https://cspec.genome.network/cspec/ui/svi/doc/GN042?version=2.3) · `643243119` | SOS2 | 1 contesti; BA1, BS1, PM2. |
| [x] Profilo installato | attivo | [GN043 v2.3](https://cspec.genome.network/cspec/ui/svi/doc/GN043?version=2.3) · `643243120` | PTPN11 | 1 contesti; BA1, BS1, PM2. |
| [x] Profilo installato | attivo | [GN044 v2.3](https://cspec.genome.network/cspec/ui/svi/doc/GN044?version=2.3) · `643243121` | KRAS | 1 contesti; BA1, BS1, PM2. |
| [x] Profilo installato | attivo | [GN045 v2.3](https://cspec.genome.network/cspec/ui/svi/doc/GN045?version=2.3) · `643243122` | MAP2K1 | 1 contesti; BA1, BS1, PM2. |
| [x] Profilo installato | attivo | [GN046 v2.3](https://cspec.genome.network/cspec/ui/svi/doc/GN046?version=2.3) · `643243123` | HRAS | 1 contesti; BA1, BS1, PM2. |
| [x] Profilo installato | attivo | [GN047 v2.3](https://cspec.genome.network/cspec/ui/svi/doc/GN047?version=2.3) · `643243124` | RIT1 | 1 contesti; BA1, BS1, PM2. |
| [x] Profilo installato | attivo | [GN048 v2.3](https://cspec.genome.network/cspec/ui/svi/doc/GN048?version=2.3) · `643243125` | MAP2K2 | 1 contesti; BA1, BS1, PM2. |
| [x] Profilo installato | attivo | [GN049 v2.3](https://cspec.genome.network/cspec/ui/svi/doc/GN049?version=2.3) · `643243126` | BRAF | 1 contesti; BA1, BS1, PM2. |
| [x] Profilo installato | attivo | [GN067 v2.0](https://cspec.genome.network/cspec/ui/svi/doc/GN067?version=2.0) · `643243144` | SCN1A | 3 contesti; BA1, BS1, PM2. |
| [x] Profilo installato | attivo | [GN068 v2.0](https://cspec.genome.network/cspec/ui/svi/doc/GN068?version=2.0) · `643243145` | SCN2A | 1 contesti; BS1, PM2. Criteri sospesi/non applicabili: BA1. |
| [x] Profilo installato | attivo | [GN069 v2.1](https://cspec.genome.network/cspec/ui/svi/doc/GN069?version=2.1) · `643243146` | SCN3A | 1 contesti; BS1, PM2. Criteri sospesi/non applicabili: BA1. |
| [x] Profilo installato | attivo | [GN070 v2.0](https://cspec.genome.network/cspec/ui/svi/doc/GN070?version=2.0) · `643243147` | SCN8A | 1 contesti; BS1, PM2. Criteri sospesi/non applicabili: BA1. |
| [x] Profilo installato | attivo | [GN071 v2.0](https://cspec.genome.network/cspec/ui/svi/doc/GN071?version=2.0) · `643243148` | F8 | 1 contesti; BA1, BS1, PM2. Condizioni: conteggi per sesso espliciti e coerenti. |
| [x] Profilo installato | attivo | [GN076 v2.0](https://cspec.genome.network/cspec/ui/svi/doc/GN076?version=2.0) · `643243153` | SCN1B | 2 contesti; BA1, BS1, PM2. |
| [x] Profilo installato | attivo | [GN077 v1.3](https://cspec.genome.network/cspec/ui/svi/doc/GN077?version=1.3) · `1526222369` | PALB2 | 2 contesti; BA1, BS1, PM2. Criteri sospesi/non applicabili: BA1, BS1. Condizioni: copertura richiesta dalla fonte. |
| [x] Profilo installato | attivo | [GN078 v1.1](https://cspec.genome.network/cspec/ui/svi/doc/GN078?version=1.1) · `1527855768` | VHL | 1 contesti; BA1, BS1, PM2. |
| [x] Profilo installato | attivo | [GN079 v1.1](https://cspec.genome.network/cspec/ui/svi/doc/GN079?version=1.1) · `1527857191` | GP1BA | 1 contesti; BA1, BS1, PM2. Prima tranche verificata il 18/11/2026; vie extra/validazione clinica restano separate. |
| [x] Profilo installato | attivo | [GN080 v2.1](https://cspec.genome.network/cspec/ui/svi/doc/GN080?version=2.1) · `1527859065` | F9 | 1 contesti; BA1, BS1, PM2. Condizioni: conteggi per sesso espliciti e coerenti. |
| [x] Profilo installato | attivo | [GN081 v1.0](https://cspec.genome.network/cspec/ui/svi/doc/GN081?version=1.0) · `1528062428` | VWF | 3 contesti; BA1, BS1, PM2. Condizioni: versione HTML pubblicata verificata separatamente dal JSON riaperto. |
| [x] Profilo installato | attivo | [GN082 v1.1](https://cspec.genome.network/cspec/ui/svi/doc/GN082?version=1.1) · `1528071540` | GP1BB | 1 contesti; BA1, BS1, PM2. Prima tranche verificata il 18/11/2026; vie extra/validazione clinica restano separate. |
| [x] Profilo installato | attivo | [GN083 v1.1](https://cspec.genome.network/cspec/ui/svi/doc/GN083?version=1.1) · `1528072656` | GP9 | 1 contesti; BA1, BS1, PM2. Prima tranche verificata il 18/11/2026; vie extra/validazione clinica restano separate. |
| [x] Profilo installato | attivo | [GN084 v1.1](https://cspec.genome.network/cspec/ui/svi/doc/GN084?version=1.1) · `1528074035` | SERPINC1 | 1 contesti; BA1, BS1, PM2. Condizioni: verifica documentata delle condizioni/eccezioni alleliche; versione HTML pubblicata verificata separatamente dal JSON riaperto. |
| [x] Profilo installato | attivo | [GN085 v4.0](https://cspec.genome.network/cspec/ui/svi/doc/GN085?version=4.0) · `1528338164` | HNF4A | 1 contesti; BA1, BS1, PM2. |
| [x] Profilo installato | attivo | [GN086 v3.1](https://cspec.genome.network/cspec/ui/svi/doc/GN086?version=3.1) · `1528339124` | GCK | 1 contesti; BA1, BS1, PM2. Condizioni: mappatura ereditarietà con fonte esplicita. |
| [x] Profilo installato | attivo | [GN087 v1.4](https://cspec.genome.network/cspec/ui/svi/doc/GN087?version=1.4) · `1528438503` | MRAS | 1 contesti; BA1, BS1, PM2. |
| [x] Profilo installato | attivo | [GN088 v1.3](https://cspec.genome.network/cspec/ui/svi/doc/GN088?version=1.3) · `1529230108` | RMRP | 1 contesti; BA1, BS1, PM2. Condizioni: copertura richiesta dalla fonte. |
| [x] Profilo installato | attivo | [GN089 v2.1](https://cspec.genome.network/cspec/ui/svi/doc/GN089?version=2.1) · `1529292804` | APC | 1 contesti; BA1, BS1, PM2. Condizioni: subset non-cancer acquisito separatamente con cache e release storiche; nessun riuso Joint v4; verifica documentata delle condizioni/eccezioni alleliche. |
| [x] Profilo installato | attivo | [GN090 v1.0](https://cspec.genome.network/cspec/ui/svi/doc/GN090?version=1.0) · `1529372875` | VWF | 1 contesti; BA1, BS1, PM2. Condizioni: versione HTML pubblicata verificata separatamente dal JSON riaperto. |
| [x] Profilo installato | attivo | [GN091 v1.2](https://cspec.genome.network/cspec/ui/svi/doc/GN091?version=1.2) · `1529725542` | IDUA | 1 contesti; BA1, BS1, PM2. |
| [x] Profilo installato | attivo | [GN092 v1.2](https://cspec.genome.network/cspec/ui/svi/doc/GN092?version=1.2) · `1530970800` | BRCA1 | 1 contesti; BA1, BS1, PM2. Condizioni: subset non-cancer acquisito separatamente con cache e release storiche; nessun riuso Joint v4; verifica documentata delle condizioni/eccezioni alleliche; copertura richiesta dalla fonte. |
| [x] Profilo installato | attivo | [GN094 v1.3](https://cspec.genome.network/cspec/ui/svi/doc/GN094?version=1.3) · `1532496151` | LZTR1 | 2 contesti; BA1, BS1, PM2. Criteri sospesi/non applicabili: BA1, BS1. |
| [x] Profilo installato | attivo | [GN095 v1.0](https://cspec.genome.network/cspec/ui/svi/doc/GN095?version=1.0) · `1535304693` | MYBPC3 | 1 contesti; BA1, BS1, PM2. Cardiomiopatie verificate il 18/11/2026; upper CI e quattro vie AC/AN; solo contesti AD espliciti. |
| [x] Profilo installato | attivo | [GN097 v1.2](https://cspec.genome.network/cspec/ui/svi/doc/GN097?version=1.2) · `1535438847` | BRCA2 | 1 contesti; BA1, BS1, PM2. Condizioni: subset non-cancer acquisito separatamente con cache e release storiche; nessun riuso Joint v4; verifica documentata delle condizioni/eccezioni alleliche; copertura richiesta dalla fonte. |
| [x] Profilo installato | attivo | [GN098 v1.0](https://cspec.genome.network/cspec/ui/svi/doc/GN098?version=1.0) · `1535821579` | TNNI3 | 1 contesti; BA1, BS1, PM2. Cardiomiopatie verificate il 18/11/2026; upper CI e quattro vie AC/AN; solo contesti AD espliciti. |
| [x] Profilo installato | attivo | [GN099 v1.0](https://cspec.genome.network/cspec/ui/svi/doc/GN099?version=1.0) · `1535826201` | TNNT2 | 2 contesti; BA1, BS1, PM2. Cardiomiopatie verificate il 18/11/2026; upper CI e quattro vie AC/AN; solo contesti AD espliciti. |
| [x] Profilo installato | attivo | [GN100 v1.0](https://cspec.genome.network/cspec/ui/svi/doc/GN100?version=1.0) · `1535827410` | TPM1 | 1 contesti; BA1, BS1, PM2. Cardiomiopatie verificate il 18/11/2026; upper CI e quattro vie AC/AN; solo contesti AD espliciti. |
| [x] Profilo installato | attivo | [GN101 v1.0](https://cspec.genome.network/cspec/ui/svi/doc/GN101?version=1.0) · `1535829283` | ACTC1 | 1 contesti; BA1, BS1, PM2. Cardiomiopatie verificate il 18/11/2026; upper CI e quattro vie AC/AN; solo contesti AD espliciti. |
| [x] Profilo installato | attivo | [GN102 v1.0](https://cspec.genome.network/cspec/ui/svi/doc/GN102?version=1.0) · `1535830819` | MYL2 | 1 contesti; BA1, BS1, PM2. Cardiomiopatie verificate il 18/11/2026; upper CI e quattro vie AC/AN; solo contesti AD espliciti. Cautela MYL2/MYL3 recessivi conservata; nessuna soglia AD estesa ad AR. |
| [x] Profilo installato | attivo | [GN103 v1.0](https://cspec.genome.network/cspec/ui/svi/doc/GN103?version=1.0) · `1535831955` | MYL3 | 1 contesti; BA1, BS1, PM2. Cardiomiopatie verificate il 18/11/2026; upper CI e quattro vie AC/AN; solo contesti AD espliciti. Cautela MYL2/MYL3 recessivi conservata; nessuna soglia AD estesa ad AR. |
| [x] Profilo installato | attivo | [GN104 v2.0](https://cspec.genome.network/cspec/ui/svi/doc/GN104?version=2.0) · `1536422175` | CYP1B1 | 1 contesti; BA1, BS1, PM2. Prima tranche verificata il 18/11/2026; vie extra/validazione clinica restano separate. |
| [x] Profilo installato | attivo | [GN105 v1.0](https://cspec.genome.network/cspec/ui/svi/doc/GN105?version=1.0) · `1537428530` | ABCD1 | 1 contesti; BA1, BS1, PM2. Condizioni: conteggi per sesso espliciti e coerenti. |
| [x] Profilo installato | attivo | [GN106 v1.0](https://cspec.genome.network/cspec/ui/svi/doc/GN106?version=1.0) · `1552193489` | RPGR | 1 contesti; BA1, BS1, PM2. Condizioni: conteggi per sesso espliciti e coerenti. |
| [x] Profilo installato | attivo | [GN112 v1.0](https://cspec.genome.network/cspec/ui/svi/doc/GN112?version=1.0) · `1562365913` | KCNQ1 | 2 contesti; BS1, PM2. Criteri sospesi/non applicabili: BA1. Condizioni: versione HTML pubblicata verificata separatamente dal JSON riaperto. |
| [x] Profilo installato | attivo | [GN113 v2.3](https://cspec.genome.network/cspec/ui/svi/doc/GN113?version=2.3) · `1562840339` | FOXN1 | 1 contesti; BA1, BS1, PM2. Condizioni: mappatura ereditarietà con fonte esplicita. |
| [x] Profilo installato | attivo | [GN114 v2.2](https://cspec.genome.network/cspec/ui/svi/doc/GN114?version=2.2) · `1564418413` | ADA | 1 contesti; BA1, BS1, PM2. Prima tranche verificata il 18/11/2026; vie extra/validazione clinica restano separate. |
| [x] Profilo installato | attivo | [GN115 v2.0](https://cspec.genome.network/cspec/ui/svi/doc/GN115?version=2.0) · `1564688423` | MLH1 | 1 contesti; BA1, BS1, PM2. Condizioni: versione HTML pubblicata verificata separatamente dal JSON riaperto. Usa HTML v2.0 pubblicato, distinto dal JSON corrente riaperto; verifica fondatrici richiesta. |
| [x] Profilo installato | attivo | [GN116 v2.2](https://cspec.genome.network/cspec/ui/svi/doc/GN116?version=2.2) · `1565017056` | DCLRE1C | 1 contesti; BA1, BS1, PM2. Prima tranche verificata il 18/11/2026; vie extra/validazione clinica restano separate. |
| [x] Profilo installato | attivo | [GN119 v2.2](https://cspec.genome.network/cspec/ui/svi/doc/GN119?version=2.2) · `1566364251` | IL7R | 1 contesti; BA1, BS1, PM2. Prima tranche verificata il 18/11/2026; vie extra/validazione clinica restano separate. |
| [x] Profilo installato | attivo | [GN120 v1.0](https://cspec.genome.network/cspec/ui/svi/doc/GN120?version=1.0) · `1566365968` | RPE65 | 1 contesti; BA1, BS1, PM2. |
| [x] Profilo installato | attivo | [GN121 v2.3](https://cspec.genome.network/cspec/ui/svi/doc/GN121?version=2.3) · `1567011294` | JAK3 | 1 contesti; BA1, BS1, PM2. Prima tranche verificata il 18/11/2026; vie extra/validazione clinica restano separate. |
| [x] Profilo installato | attivo | [GN122 v2.0](https://cspec.genome.network/cspec/ui/svi/doc/GN122?version=2.0) · `1567102254` | CTLA4 | 1 contesti; BA1, BS1, PM2. |
| [x] Profilo installato | attivo | [GN123 v2.2](https://cspec.genome.network/cspec/ui/svi/doc/GN123?version=2.2) · `1567643924` | RAG1 | 1 contesti; BA1, BS1, PM2. Prima tranche verificata il 18/11/2026; vie extra/validazione clinica restano separate. |
| [x] Profilo installato | attivo | [GN124 v2.2](https://cspec.genome.network/cspec/ui/svi/doc/GN124?version=2.2) · `1567863469` | RAG2 | 1 contesti; BA1, BS1, PM2. Prima tranche verificata il 18/11/2026; vie extra/validazione clinica restano separate. |
| [x] Profilo installato | attivo | [GN125 v2.0](https://cspec.genome.network/cspec/ui/svi/doc/GN125?version=2.0) · `1568416535` | BMPR2 | 1 contesti; BA1, BS1, PM2. |
| [x] Profilo installato | attivo | [GN126 v1.0](https://cspec.genome.network/cspec/ui/svi/doc/GN126?version=1.0) · `1570648190` | RS1 | 1 contesti; BA1, BS1, PM2. Condizioni: conteggi per sesso espliciti e coerenti. |
| [x] Profilo installato | attivo | [GN127 v1.3](https://cspec.genome.network/cspec/ui/svi/doc/GN127?version=1.3) · `1571593874` | RRAS2 | 1 contesti; BA1, BS1, PM2. |
| [x] Profilo installato | attivo | [GN128 v1.3](https://cspec.genome.network/cspec/ui/svi/doc/GN128?version=1.3) · `1571595305` | PPP1CB | 1 contesti; BA1, BS1, PM2. |
| [x] Profilo installato | attivo | [GN129 v2.2](https://cspec.genome.network/cspec/ui/svi/doc/GN129?version=2.2) · `1571601262` | IL2RG | 1 contesti; BA1, BS1, PM2. Condizioni: verifica documentata delle condizioni/eccezioni alleliche. |
| [x] Profilo installato | attivo | [GN134 v1.0](https://cspec.genome.network/cspec/ui/svi/doc/GN134?version=1.0) · `1575652663` | DNAH5 | 1 contesti; BA1, BS1, PM2. |
| [x] Profilo installato | attivo | [GN135 v1.1](https://cspec.genome.network/cspec/ui/svi/doc/GN135?version=1.1) · `1576018580` | ACVRL1 | 1 contesti; BA1, BS1, PM2. |
| [x] Profilo installato | attivo | [GN136 v1.1](https://cspec.genome.network/cspec/ui/svi/doc/GN136?version=1.1) · `1576926556` | ENG | 1 contesti; BA1, BS1, PM2. |
| [x] Profilo installato | attivo | [GN137 v2.0](https://cspec.genome.network/cspec/ui/svi/doc/GN137?version=2.0) · `1577628949` | MSH2 | 1 contesti; BA1, BS1, PM2. Condizioni: versione HTML pubblicata verificata separatamente dal JSON riaperto. Usa HTML v2.0 pubblicato, distinto dal JSON corrente riaperto; verifica fondatrici richiesta. |
| [x] Profilo installato | attivo | [GN138 v2.0](https://cspec.genome.network/cspec/ui/svi/doc/GN138?version=2.0) · `1578294898` | MSH6 | 1 contesti; BA1, BS1, PM2. Condizioni: versione HTML pubblicata verificata separatamente dal JSON riaperto. Usa HTML v2.0 pubblicato, distinto dal JSON corrente riaperto; verifica fondatrici richiesta. |
| [x] Profilo installato | attivo | [GN139 v2.0](https://cspec.genome.network/cspec/ui/svi/doc/GN139?version=2.0) · `1578297071` | PMS2 | 1 contesti; BA1, BS1, PM2. Condizioni: versione HTML pubblicata verificata separatamente dal JSON riaperto. Usa HTML v2.0 pubblicato, distinto dal JSON corrente riaperto; verifica fondatrici richiesta. |
| [x] Profilo installato | attivo | [GN141 v1.0](https://cspec.genome.network/cspec/ui/svi/doc/GN141?version=1.0) · `1610842302` | PIK3CD | 1 contesti; BA1, BS1, PM2. |
| [x] Profilo installato | attivo | [GN146 v1.0](https://cspec.genome.network/cspec/ui/svi/doc/GN146?version=1.0) · `1613756510` | NEB | 1 contesti; BA1, BS1, PM2. Condizioni: verifica documentata delle condizioni/eccezioni alleliche. |
| [x] Profilo installato | attivo | [GN147 v2.0](https://cspec.genome.network/cspec/ui/svi/doc/GN147?version=2.0) · `1615403533` | ACTA1 | 1 contesti; BA1, BS1, PM2. Condizioni: verifica documentata delle condizioni/eccezioni alleliche. |
| [x] Profilo installato | attivo | [GN148 v1.0](https://cspec.genome.network/cspec/ui/svi/doc/GN148?version=1.0) · `1616103433` | DNM2 | 1 contesti; BA1, BS1, PM2. |
| [x] Profilo installato | attivo | [GN149 v1.0](https://cspec.genome.network/cspec/ui/svi/doc/GN149?version=1.0) · `1616197519` | MTM1 | 1 contesti; BA1, BS1, PM2. |
| [x] Profilo installato | attivo | [GN150 v2.0](https://cspec.genome.network/cspec/ui/svi/doc/GN150?version=2.0) · `1616389166` | RYR1 | 1 contesti; BA1, BS1, PM2. Condizioni: verifica documentata delle condizioni/eccezioni alleliche. |
| [x] Profilo installato | attivo | [GN156 v1.0](https://cspec.genome.network/cspec/ui/svi/doc/GN156?version=1.0) · `1622722972` | OTC | 1 contesti; BA1, BS1, PM2. Condizioni: verifica documentata delle condizioni/eccezioni alleliche. |
| [x] Profilo installato | attivo | [GN157 v1.0](https://cspec.genome.network/cspec/ui/svi/doc/GN157?version=1.0) · `1623526679` | GFAP | 1 contesti; BA1, BS1, PM2. |
| [x] Profilo installato | attivo | [GN158 v1.1](https://cspec.genome.network/cspec/ui/svi/doc/GN158?version=1.1) · `1624749093` | GALT | 1 contesti; BA1, BS1, PM2. |
| [x] Profilo installato | attivo | [GN159 v1.0](https://cspec.genome.network/cspec/ui/svi/doc/GN159?version=1.0) · `1625925062` | DDX41 | 1 contesti; BA1, BS1. Criteri sospesi/non applicabili: PM2. |
| [x] Profilo installato | attivo | [GN160 v1.0](https://cspec.genome.network/cspec/ui/svi/doc/GN160?version=1.0) · `1626566550` | PIK3R1 | 1 contesti; BA1, BS1, PM2. |
| [x] Profilo installato | attivo | [GN162 v1.0](https://cspec.genome.network/cspec/ui/svi/doc/GN162?version=1.0) · `1628062284` | PAX6 | 1 contesti; BA1, BS1, PM2. |
| [x] Profilo installato | attivo | [GN163 v1.0](https://cspec.genome.network/cspec/ui/svi/doc/GN163?version=1.0) · `1670131000` | DDC | 1 contesti; BA1, BS1, PM2. |
| [x] Profilo installato | attivo | [GN164 v1.0](https://cspec.genome.network/cspec/ui/svi/doc/GN164?version=1.0) · `1670131001` | ABCA4 | 1 contesti; BA1, BS1, PM2. Condizioni: verifica documentata delle condizioni/eccezioni alleliche. |
| [x] Profilo installato | attivo | [GN167 v1.0](https://cspec.genome.network/cspec/ui/svi/doc/GN167?version=1.0) · `1733815125` | GUCY2D | 1 contesti; BA1, BS1, PM2. |
| [x] Profilo installato | attivo | [GN169 v1.0](https://cspec.genome.network/cspec/ui/svi/doc/GN169?version=1.0) · `1743586732` | ACTA1 | 1 contesti; BA1, BS1, PM2. Condizioni: verifica documentata delle condizioni/eccezioni alleliche. |
| [x] Profilo installato | attivo | [GN170 v1.0](https://cspec.genome.network/cspec/ui/svi/doc/GN170?version=1.0) · `1745574685` | HBB | 1 contesti; BA1, BS1, PM2. Condizioni: verifica documentata delle condizioni/eccezioni alleliche; copertura richiesta dalla fonte. |
| [x] Profilo installato | attivo | [GN173 v1.0](https://cspec.genome.network/cspec/ui/svi/doc/GN173?version=1.0) · `1745680629` | HBA2 | 1 contesti; BA1, BS1, PM2. Condizioni: verifica documentata delle condizioni/eccezioni alleliche; copertura richiesta dalla fonte. |
| [x] Profilo installato | attivo | [GN179 v2.0](https://cspec.genome.network/cspec/ui/svi/doc/GN179?version=2.0) · `1795775094` | RYR1 | 1 contesti; BA1, BS1, PM2. Condizioni: verifica documentata delle condizioni/eccezioni alleliche. |
| [x] Profilo installato | attivo | [GN180 v2.0](https://cspec.genome.network/cspec/ui/svi/doc/GN180?version=2.0) · `1807907472` | DYSF | 1 contesti; BA1, BS1, PM2. Condizioni: verifica documentata delle condizioni/eccezioni alleliche. |
| [x] Profilo installato | attivo | [GN184 v2.0](https://cspec.genome.network/cspec/ui/svi/doc/GN184?version=2.0) · `1811993358` | SGCB | 1 contesti; BA1, BS1, PM2. Condizioni: verifica documentata delle condizioni/eccezioni alleliche. |
| [x] Profilo installato | attivo | [GN185 v2.0](https://cspec.genome.network/cspec/ui/svi/doc/GN185?version=2.0) · `1812015340` | SGCG | 1 contesti; BA1, BS1, PM2. Condizioni: verifica documentata delle condizioni/eccezioni alleliche. |
| [x] Profilo installato | attivo | [GN186 v2.0](https://cspec.genome.network/cspec/ui/svi/doc/GN186?version=2.0) · `1812027476` | SGCD | 1 contesti; BA1, BS1, PM2. Condizioni: verifica documentata delle condizioni/eccezioni alleliche. |
| [x] Profilo installato | attivo | [GN187 v2.0](https://cspec.genome.network/cspec/ui/svi/doc/GN187?version=2.0) · `1812056150` | CAPN3 | 1 contesti; BA1, BS1, PM2. Condizioni: verifica documentata delle condizioni/eccezioni alleliche. |
| [x] Profilo installato | attivo | [GN188 v2.0](https://cspec.genome.network/cspec/ui/svi/doc/GN188?version=2.0) · `1812076198` | ANO5 | 1 contesti; BA1, BS1, PM2. Condizioni: verifica documentata delle condizioni/eccezioni alleliche. |
| [x] Profilo installato | attivo | [GN189 v2.0](https://cspec.genome.network/cspec/ui/svi/doc/GN189?version=2.0) · `1812104365` | SGCA | 1 contesti; BA1, BS1, PM2. Condizioni: verifica documentata delle condizioni/eccezioni alleliche. |
| [x] Profilo installato | attivo | [GN208 v1.0](https://cspec.genome.network/cspec/ui/svi/doc/GN208?version=1.0) · `94412675` | AIPL1 | 1 contesti; BA1, BS1, PM2. |
| [x] Profilo installato | attivo | [GN226 v1.0](https://cspec.genome.network/cspec/ui/svi/doc/GN226?version=1.0) · `485570939` | CEP290 | 1 contesti; BA1, BS1, PM2. |

Rigenerazione: `python scripts/build_acmg_population_vcep_todo.py`. Le priorità sono una valutazione di implementazione; `P2` non significa che le condizioni cliniche siano già state verificate.
