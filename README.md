# Rete delle interazioni farmacocinetiche tra farmaci

Progetto d'esame per il corso di Statistical Analysis of Network Data (laurea magistrale in Statistics and Data Science, Università di Firenze).

Analisi di una rete orientata di 86 farmaci: un arco i → j indica che il farmaco i (perpetratore) cambia in modo clinicamente rilevante l'esposizione al farmaco j (vittima), misurata in uno studio clinico. L'analisi usa statistiche di rete e dei nodi, grafo casuale semplice e non omogeneo, p1, ERGM (attributi, Markov, circuito sociale) con verifica dell'adeguatezza, modello a blocchi stocastici (SBM) e modello a spazio latente basato sulle distanze (DLSM). L'ultima parte misura un problema proprio di questa rete: un arco mancante può essere una coppia mai studiata.

## Contenuto

| Cartella o file | Che cosa contiene |
| --- | --- |
| `01_costruzione_rete.R` | dai dati originali alla rete di 86 farmaci con i loro attributi |
| `02_analisi.R` | tutta l'analisi, divisa come le slide (vedi sotto); circa 20 minuti |
| `dati/` | `drugbank_mappings.tsv`; gli altri due file di dati vanno scaricati (vedi «Come riprodurre») |
| `output/` | figure e log prodotti dagli script; i file `.RData` non sono inclusi perché li ricreano gli script |
| `slide/Presentazione_PK-DDI.pdf` | slide con i risultati, con le slide di riserva in appendice |
| `slide/Presentazione_PK-DDI_senza_appendice.pdf` | le stesse slide senza appendice: le 22 da presentare |
| `slide/latex/` | sorgente Beamer (`main.tex`, tema metropolis) con le figure; si compila con XeLaTeX |

Gli script sono divisi con i titoli delle slide:

| Sezione | Slide |
| --- | --- |
| I dati e la rete | PK-DDI DB; Dalla banca dati a una rete di 86 farmaci; Il codice ATC; Gli attributi dei farmaci e delle interazioni (`01_costruzione_rete.R`); La rete |
| Statistiche di rete | Densità, reciprocità, transitività; Mescolamento assortativo |
| Statistiche dei nodi | Gradi; Le tre centralità; Identikit dei farmaci centrali |
| Modelli per grafi casuali | Il riferimento (SRG) e il modello scelto; SRG contro modello scelto; Perché non gli altri modelli |
| Modelli a variabili latenti | SBM: quattro blocchi di ruolo; Chi c'è nei blocchi; DLSM: i farmaci in uno spazio latente; DLSM: la distanza è simmetrica |
| I problemi della nostra rete | Uno zero non è un'assenza di interazione; I gradi misurano soprattutto quanto un farmaco è stato studiato |

## Come riprodurre

1. Scaricare nella cartella `dati/`, con questi nomi:
   - `PK-DDI_DB.xlsx`: il file `PK-DDI DB.xlsx` del repository https://github.com/harryscpt/pk-ddip
   - `WHO_ATC-DDD_2026-04-25.csv`: il file `WHO ATC-DDD 2026-04-25.csv` del repository https://github.com/fabkury/atcd (con una versione più recente della classificazione qualche farmaco potrebbe cambiare gruppo)
2. Aprire R nella cartella principale del repository ed eseguire `source("01_costruzione_rete.R")` e poi `source("02_analisi.R")`. Il primo script crea in `dati/` la rete (`nodi.csv`, `archi.csv`, `rete_pkddi.RData`), il secondo scrive figure e risultati in `output/`. I semi sono fissati, quindi si ottengono i numeri delle slide.

Pacchetti: `readxl`, `igraph`, `ergm` (con `network`), `intergraph`, `sbm`, `latentnet`; conviene installare anche `Rglpk`, che `ergm` usa, se c'è, per i passi di programmazione lineare della stima MCMC. Per i caratteri accentati nelle figure conviene una sessione R in UTF-8.

## Scelte di stima

- Rettangoli alternati: la rete è sparsa (densità 0.06), quindi si usa una catena: 100 000 passi iniziali, poi 10 000 tra una rete e la successiva.
- Grafo non omogeneo e p1: 21 farmaci non sono mai perpetratori e 7 non sono mai vittime, quindi 28 coefficienti sono −∞. Il BIC di questi due modelli non è confrontabile con quello degli altri: la penalità non conta i 28 parametri infiniti e, per il grafo non omogeneo, `ergm` lo calcola su 5077 coppie invece di 7310 (R lo segnala). Per questo li confronto con gli altri modelli solo attraverso le reti simulate.
- p1 (`ergm(net ~ edges + sender + receiver + mutual)`): restano 144 parametri da stimare. Con le impostazioni predefinite di `ergm` 4 il campionatore MCMC adatta la lunghezza della catena calcolando a ogni passo la dimensione campionaria effettiva di tutte le 144 statistiche, e la stima richiede ore. Con `MCMLE.effectiveSize = NULL` il campione MCMC ha dimensione fissa e la stima richiede circa 6 minuti.
- Circuito sociale: il peso delle statistiche alternate si sceglie con il BIC tra λ = 2 (`decay = log(2)`) e `decay = 1` (vince `decay = 1`).
- Gli attributi distinguono il ruolo di perpetratore (`nodeofactor`) e di vittima (`nodeifactor`), perché la rete è orientata.
- k-stelle alternate: in `ergm` il coefficiente di `gwodegree` ha il segno opposto al parametro delle k-stelle alternate (`gwdegree` e `altkstar` sono equivalenti insieme al termine `edges`: Hunter, 2007, eq. 13). Il coefficiente negativo stimato vuol dire quindi centralizzazione: pochi perpetratori fanno molti archi.
- DLSM: `ergmm()` richiede un oggetto `network`; `asNetwork()` non converte gli attributi degli archi di questa rete, quindi la rete si costruisce dalla matrice di adiacenza.

## Scelte di costruzione

- Si tengono solo gli studi tra due farmaci singoli (si escludono le associazioni, per esempio `DB00503/DB01601`); per le coppie ripetute si usa la mediana del rapporto di AUC.
- **Arco i → j** se il rapporto di AUC è ≥ 1.25 (aumento dell'esposizione, inibizione) oppure ≤ 0.80 (riduzione, induzione): sono i limiti di "nessun effetto" della guida FDA sugli studi di interazione (2020). Le coppie studiate con rapporto tra 0.80 e 1.25 non sono archi.
- **Sottorete**: il 5-core della rete completa (476 farmaci, 1226 archi), cioè i farmaci con almeno 5 interazioni rilevanti con altri farmaci del nucleo: 86 farmaci e 444 archi.
- **Attributi**: gruppo ATC di primo livello (J antinfettivi, C cardiovascolari, L antineoplastici e immunomodulatori, N sistema nervoso, Altro) e sottogruppo di secondo livello. Se un farmaco ha codici in più gruppi si usa un ordine fisso che mette prima gli usi sistemici (J, H, C, N, …) e per ultimi quelli topici (D, S). Per gli archi: tipo (aumento o riduzione dell'AUC) e intensità secondo le classi FDA (debole < 2, moderata 2–5, forte ≥ 5 volte).

## Limiti

- Un arco mancante può voler dire "nessuna interazione" oppure "coppia mai studiata": tra gli 86 farmaci solo il 9% delle coppie ordinate è stato studiato, e il 97% degli zeri sono coppie mai studiate (sezione «I problemi della nostra rete» di `02_analisi.R`). La rete descrive le interazioni documentate nelle schede tecniche, non tutte quelle esistenti.
- Gli studi di interazione si fanno soprattutto con perpetratori di riferimento (rifampicina, ketoconazolo, …) e vittime di riferimento (midazolam, digossina, …): parte della struttura della rete riflette come vengono disegnati gli studi.

## Dati e licenze

1. **PK-DDI DB** — Jang H.Y., Song J., Kim J.H., Lee H., Kim I.W., Moon B., Oh J.M. (2022). *Machine learning-based quantitative prediction of drug exposure in drug-drug interactions using drug label information*. npj Digital Medicine 5:88. https://doi.org/10.1038/s41746-022-00639-0
   Gli autori hanno estratto a mano dalle schede tecniche FDA (DailyMed, sezioni di farmacologia clinica e interazioni) gli studi di interazione. Ogni riga contiene il perpetratore (`d1Code`), la vittima (`d2Code`) e il rapporto tra l'AUC della vittima con e senza il perpetratore (`AUC FC`). Il repository degli autori non indica una licenza, quindi qui non si ridistribuiscono né il file né la rete che se ne ricava.
2. **Nomi dei farmaci** — `drugbank_mappings.tsv` del progetto INDRA, che riporta il vocabolario aperto di DrugBank (licenza CC0): https://github.com/sorgerlab/indra/blob/master/indra/resources/drugbank_mappings.tsv. È incluso in `dati/`.
3. **Classificazione ATC dell'OMS** — `WHO ATC-DDD 2026-04-25.csv` da https://github.com/fabkury/atcd (CC BY-NC-SA 4.0); non è incluso.
4. **Farmaci indice FDA** (solo per l'interpretazione: sezioni «Chi c'è nei blocchi» e «I gradi misurano soprattutto quanto un farmaco è stato studiato» di `02_analisi.R`) — pagina FDA *Drug Development and Drug Interactions: Table of Substrates, Inhibitors and Inducers* (aggiornata al 5 giugno 2023): https://www.fda.gov/drugs/drug-interactions-labeling/drug-development-and-drug-interactions-table-substrates-inhibitors-and-inducers
   - Tabelle 2-1, 2-2 e 2-3: esempi di substrati, inibitori e induttori del CYP indicati come farmaci indice per gli studi clinici di interazione. Tra gli 86 ci sono midazolam, repaglinide e omeprazolo (substrati); gemfibrozil, fluconazolo, claritromicina, itraconazolo, eritromicina e verapamil (inibitori); carbamazepina, fenitoina e rifampicina (induttori). Il ketoconazolo non c'è: per la FDA è solo un inibitore in vitro (tabella 1-2).
   - Tabella 3-1: esempi di substrati *in vitro* dei trasportatori (la pagina non ha una tabella clinica per i trasportatori). Tra gli 86 ci sono digossina, rosuvastatina, pravastatina, metformina e pitavastatina; si usa solo per commentare i blocchi dello SBM nelle slide.

## Licenza

Gli script R sono rilasciati con licenza MIT (file `LICENSE`). I dati restano soggetti alle licenze delle rispettive fonti.
