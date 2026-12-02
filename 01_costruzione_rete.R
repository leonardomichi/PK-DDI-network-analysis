#======================================================================
#  Progetto SAND - Rete delle interazioni farmacocinetiche tra farmaci
#  Script 1 di 2: costruzione della rete
#======================================================================

library(readxl)
library(igraph)


#======================================================================
#  I dati e la rete
#======================================================================

# ---------------------------------------------------------------------
# PK-DDI DB: le interazioni sono già misurate e orientate
# ---------------------------------------------------------------------
pk = as.data.frame(read_excel("dati/PK-DDI_DB.xlsx"))
names(pk) = c("perpetratore", "vittima", "auc_fc")
nrow(pk)

# ---------------------------------------------------------------------
# Dalla banca dati a una rete di 86 farmaci
# ---------------------------------------------------------------------
singolo = function(x) grepl("^DB[0-9]{5}$", x)
pk = pk[singolo(pk$perpetratore) & singolo(pk$vittima) &
        pk$perpetratore != pk$vittima, ]
nrow(pk)

pk = aggregate(auc_fc ~ perpetratore + vittima, data = pk, FUN = median)
nrow(pk)

pk$rilevante = pk$auc_fc >= 1.25 | pk$auc_fc <= 0.80
table(pk$rilevante)

pk$effetto = ifelse(pk$auc_fc > 1, "aumento AUC", "riduzione AUC")
pk$intensita = cut(pmax(pk$auc_fc, 1 / pk$auc_fc),
                   breaks = c(0, 1.25, 2, 5, Inf), right = FALSE,
                   labels = c("nessuna", "debole", "moderata", "forte"))

archi_tutti = pk[pk$rilevante, c("perpetratore", "vittima", "auc_fc",
                                 "effetto", "intensita")]
g_tutti = graph_from_data_frame(archi_tutti, directed = TRUE)
vcount(g_tutti); ecount(g_tutti)

cn = coreness(as_undirected(g_tutti, mode = "collapse"))
table(cn)
sapply(1:7, function(k) sum(cn >= k))
g = induced_subgraph(g_tutti, names(cn)[cn >= 5])
vcount(g); ecount(g)

# ---------------------------------------------------------------------
# Il codice ATC: come si legge
# ---------------------------------------------------------------------
voc = read.delim("dati/drugbank_mappings.tsv", quote = "")
voc = voc[voc$NAMESPACE == "NAME", ]
nomi = setNames(voc$ID, voc$DRUGBANK_ID)

atc = read.csv("dati/WHO_ATC-DDD_2026-04-25.csv")
atc5 = unique(atc[nchar(atc$atc_code) == 7, c("atc_code", "atc_name")])

codici_atc = function(nome) {
  n = tolower(nome)
  cod = atc5$atc_code[tolower(atc5$atc_name) == n]
  if (length(cod) == 0)
    cod = atc5$atc_code[grepl(paste0("\\b", n, "\\b"), tolower(atc5$atc_name))]
  unique(cod)
}
sinonimi = c("Cyclosporine" = "ciclosporin", "Glyburide" = "glibenclamide",
             "St. John's Wort" = "hyperici herba")

id = V(g)$name
nome = unname(nomi[id])
cod = lapply(nome, function(x)
  codici_atc(ifelse(x %in% names(sinonimi), sinonimi[x], x)))
any(lengths(cod) == 0)

priorita = c("J", "H", "C", "N", "B", "A", "M", "R", "G", "L", "P", "V", "D", "S")
gruppo1 = sapply(cod, function(x) {
  l1 = unique(substr(x, 1, 1)); l1[which.min(match(l1, priorita))] })
sottogruppo = vapply(seq_along(cod), function(i) {
  s = substr(cod[[i]][substr(cod[[i]], 1, 1) == gruppo1[i]], 1, 3)
  names(sort(table(s), decreasing = TRUE))[1] }, "")

# ---------------------------------------------------------------------
# Gli attributi dei farmaci e delle interazioni
# ---------------------------------------------------------------------
gruppo = ifelse(gruppo1 %in% c("J", "C", "L", "N"), gruppo1, "Altro")
etichette = c(J = "Antinfettivi (J)", C = "Cardiovascolari (C)",
              L = "Antineoplastici e immunomod. (L)", N = "Sistema nervoso (N)",
              Altro = "Altro (A, B, G, H, M, R)")
V(g)$nome = nome
V(g)$atc = sapply(cod, paste, collapse = "|")
V(g)$gruppo = gruppo
V(g)$sottogruppo = sottogruppo
table(V(g)$gruppo)

liv2 = setNames(atc$atc_name[nchar(atc$atc_code) == 3],
                atc$atc_code[nchar(atc$atc_code) == 3])
V(g)$nome_sottogruppo = tolower(liv2[V(g)$sottogruppo])

nodi = data.frame(id = id, nome = V(g)$nome, gruppo = V(g)$gruppo,
                  sottogruppo = V(g)$sottogruppo,
                  nome_sottogruppo = V(g)$nome_sottogruppo, atc = V(g)$atc)
archi = igraph::as_data_frame(g, what = "edges")
write.csv(nodi, "dati/nodi.csv", row.names = FALSE)
write.csv(archi, "dati/archi.csv", row.names = FALSE)
studi = pk[, c("perpetratore", "vittima", "auc_fc", "rilevante", "effetto", "intensita")]
save(g, nodi, archi, etichette, g_tutti, studi, file = "dati/rete_pkddi.RData")
