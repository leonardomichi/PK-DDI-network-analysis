#======================================================================
#  Progetto SAND - Rete delle interazioni farmacocinetiche tra farmaci
#  Script 2 di 2: analisi della rete
#======================================================================

library(igraph)
library(network)
library(ergm)
library(intergraph)
library(sbm)
library(latentnet)

load("dati/rete_pkddi.RData")
dir.create("output", showWarnings = FALSE)

set.seed(2026)

gruppo = factor(V(g)$gruppo, levels = c("J", "C", "L", "N", "Altro"))
colori = c(J = "#C0392B", C = "#2471A3", L = "#7D3C98", N = "#D68910",
           Altro = "#7F8C8D")


#======================================================================
#  I dati e la rete
#======================================================================

# ---------------------------------------------------------------------
# Gli attributi dei farmaci e delle interazioni
# ---------------------------------------------------------------------
table(gruppo)
table(E(g)$effetto)
table(E(g)$effetto, E(g)$intensita)[, -1]

# ---------------------------------------------------------------------
# La rete
# ---------------------------------------------------------------------
g
vcount(g); ecount(g)
is_directed(g)

k_out = degree(g, mode = "out")
k_in = degree(g, mode = "in")
ruolo = ifelse(k_in == 0, "solo perpetratore",
               ifelse(k_out == 0, "solo vittima", "entrambi"))
table(ruolo)

components(g, mode = "weak")$no
components(g, mode = "strong")$no
cfc = components(g, mode = "strong")
table(cfc$csize)
V(g)$nome[cfc$membership == which.max(cfc$csize)]

png("output/fig_rete.png", width = 1900, height = 1700, res = 200)
par(mar = c(0, 0, 0, 0))
V(g)$color = colori[as.character(gruppo)]
E(g)$color = ifelse(E(g)$effetto == "aumento AUC", "#E6B0AA80", "#A9CCE380")
plot(g, layout = layout_with_fr(g, niter = 2000),
     vertex.size = 3 + 1.2 * sqrt(degree(g)), vertex.frame.color = "white",
     vertex.label = ifelse(degree(g) >= 15, V(g)$nome, NA),
     vertex.label.cex = 0.75, vertex.label.color = "black",
     edge.arrow.size = 0.25, edge.width = 0.7)
legend("topleft", legend = etichette[levels(gruppo)], pt.bg = colori,
       pch = 21, col = "white", pt.cex = 2, bty = "n")
legend("bottomright", legend = c("aumento AUC (inibizione)", "riduzione AUC (induzione)"),
       col = c("#D98880", "#7FB3D5"), lwd = 3, bty = "n")
dev.off()


#======================================================================
#  Statistiche di rete
#======================================================================

# ---------------------------------------------------------------------
# Densità, reciprocità, transitività
# ---------------------------------------------------------------------
Y = as_adjacency_matrix(g, sparse = F)
diag(Y) = NA
n = ncol(Y)

rho = sum(Y, na.rm = T)/(n*(n-1))
rho
edge_density(g)

unlist(dyad_census(g))
(dyad_census(g)$mut + dyad_census(g)$asym) / choose(vcount(g), 2)

num = sum(Y * t(Y), na.rm = T)
den = sum(Y, na.rm = T)
R = num/den
R
reciprocity(g)

census.labels = c('vuota',
                  'A->B, C',
                  'A<->B, C',
                  'A<-B->C',
                  'A->B<-C',
                  'A->B->C',
                  'A<->B<-C',
                  'A<->B->C',
                  'A->B<-C, A->C',
                  'A<-B<-C, A->C',
                  'A<->B<->C',
                  'A<-B->C, A<->C',
                  'A->B<-C, A<->C',
                  'A->B->C, A<->C',
                  'A->B<->C, A<->C',
                  'A<->B<->C, A<->C')
triadi = data.frame(census.labels, n = triad_census(g))
triadi

gu = as_undirected(g, mode = "collapse")
tr = transitivity(gu)
tr

dens.u = edge_density(gu)
odd.tr = tr/(1 - tr)
odd.dens = dens.u/(1 - dens.u)
odd.tr/odd.dens

# ---------------------------------------------------------------------
# Mescolamento assortativo: chi interagisce con chi
# ---------------------------------------------------------------------
modularity(g, membership = as.integer(gruppo))
assortativity_nominal(g, types = as.integer(gruppo), directed = TRUE)
assortativity_degree(g, directed = TRUE)

mix = table(perpetratore = gruppo[as.integer(tail_of(g, E(g)))],
            vittima = gruppo[as.integer(head_of(g, E(g)))])
mix


#======================================================================
#  Statistiche dei nodi
#======================================================================

# ---------------------------------------------------------------------
# Gradi: pochi perpetratori, molte vittime
# ---------------------------------------------------------------------
summary(k_out); summary(k_in)
sd(k_out); sd(k_in)
cor(k_out, k_in)
head(sort(setNames(k_out, V(g)$nome), decreasing = TRUE))
head(sort(setNames(k_in, V(g)$nome), decreasing = TRUE))

centr_degree(g, mode = "out", loops = F)$centralization
centr_degree(g, mode = "in", loops = F)$centralization

aggregate(cbind(k_out, k_in) ~ gruppo, data = data.frame(k_out, k_in, gruppo), FUN = mean)

sum(sort(k_out, decreasing = TRUE)[1:10]) / ecount(g)
c(perpetratori = sum(k_out > 0), vittime = sum(k_in > 0))

png("output/fig_gradi.png", width = 2200, height = 800, res = 220)
par(mfrow = c(1, 3), mar = c(4.2, 4.2, 2, 1))
hist(k_out, breaks = 20, col = "lightgray", main = "Grado uscente",
     xlab = "numero di vittime", ylab = "farmaci")
hist(k_in, breaks = 20, col = "lightgray", main = "Grado entrante",
     xlab = "numero di perpetratori", ylab = "farmaci")
plot(k_out, k_in, pch = 21, bg = colori[as.character(gruppo)], col = "white",
     cex = 1.6, xlab = "grado uscente", ylab = "grado entrante",
     main = "Uscente e entrante")
dev.off()

# ---------------------------------------------------------------------
# Le tre centralità
# ---------------------------------------------------------------------
Y.sy = as_adjacency_matrix(gu, sparse = FALSE)
diag(Y.sy) = NA

zid = rowSums(Y.sy, na.rm = T)
zid.st = zid/(n-1)
summary(zid.st)
summary(degree(gu, normalized = T))

D = distances(gu)
zic = 1/rowSums(D)
zic.st = zic*(n-1)
summary(zic.st)
summary(closeness(gu, normalized = T))

zib = betweenness(gu, directed = F, normalized = F)
zib.st = zib*2/((n-1)*(n-2))
summary(zib.st)

centr = data.frame(nome = V(g)$nome, gruppo = gruppo, k_out = k_out, k_in = k_in,
                   grado = zid.st, vicinanza = zic.st, intermediazione = zib.st)
rownames(centr) = NULL
top = function(v, k = 5) head(centr[order(-centr[[v]]), c("nome", "gruppo", v)], k)
top("grado"); top("vicinanza"); top("intermediazione")

d.centralization = function(c){
  n = length(c)
  max.cd = max(c)
  num = sum(max.cd - c)
  den = (n-1)*(n-2)
  return(num/den)
}
c.centralization = function(c){
  n = length(c)
  max.cd = max(c)
  num = sum(max.cd - c)
  den = (n-2)/(2*n-3)
  return(num/den)
}
b.centralization = function(c){
  n = length(c)
  max.cd = max(c)
  num = sum(max.cd - c)
  den = (n-1)^2*(n-2)/2
  return(num/den)
}
c(grado = d.centralization(zid), vicinanza = c.centralization(zic),
  intermediazione = b.centralization(zib))
centr_degree(gu, loops = F)$centralization
centr_clo(gu)$centralization
centr_betw(gu, directed = F)$centralization

disegna = function(z, titolo, scala) {
  ord = order(z, decreasing = T)
  col = rep("orange", n)
  col[ord[1:3]] = "lightblue"
  col[ord[(n-2):n]] = "gray"
  etich = rep(NA, n)
  etich[ord[1:3]] = V(g)$nome[ord[1:3]]
  plot(gu, layout = lay.u, vertex.size = 2 + z*scala, vertex.color = col,
       vertex.label = etich, vertex.label.cex = 1.1, vertex.label.color = "black",
       vertex.label.family = "sans", vertex.label.font = 2,
       edge.color = "gray80", main = titolo)
}
lay.u = layout_with_fr(gu, niter = 2000)
png("output/fig_centralita.png", width = 3000, height = 1100, res = 200)
par(mfrow = c(1, 3), mar = c(0, 0, 2, 0))
disegna(zid.st, "Grado", 25)
disegna(zic.st, "Vicinanza", 12)
disegna(zib.st, "Intermediazione", 60)
dev.off()

# ---------------------------------------------------------------------
# Identikit dei farmaci centrali
# ---------------------------------------------------------------------
round(cor(centr[, c("grado", "vicinanza", "intermediazione")], method = "spearman"), 2)

primi = unique(unlist(lapply(c("grado", "vicinanza", "intermediazione"),
                             function(v) order(-centr[[v]])[1:10])))
identikit = centr[primi, ]
identikit$ruolo = ifelse(identikit$k_in == 0, "solo perpetratore",
                         ifelse(identikit$k_out == 0, "solo vittima",
                                ifelse(identikit$k_out > identikit$k_in, "piu' perpetratore",
                                       "piu' vittima")))
identikit[order(-identikit$grado), ]
table(identikit$gruppo)
table(identikit$ruolo)
table(V(g)$gruppo[neighbors(g, which(V(g)$nome == "Rifampicin"), mode = "out")])

save(centr, identikit, file = "output/centralita.RData")


#======================================================================
#  Modelli per grafi casuali
#======================================================================

# ---------------------------------------------------------------------
# Il riferimento (SRG) e il modello scelto
# ---------------------------------------------------------------------
Y = as_adjacency_matrix(g, sparse = F)
diag(Y) = NA
n = nrow(Y)

net = network(Y, directed = T)
net
net %v% "gruppo" = V(g)$gruppo
antinf = as.numeric(V(g)$gruppo == "J")
net %v% "antinf" = antinf

mod0 = ergm(net ~ edges)
summary(mod0)
exp(coef(mod0))
exp(coef(mod0))/(1 + exp(coef(mod0)))
edge_density(g)

sc.l2 = ergm(net ~ edges + mutual +
               gwidegree(decay = log(2), fixed = T) + gwodegree(decay = log(2), fixed = T) +
               gwesp(decay = log(2), fixed = T) + gwdsp(decay = log(2), fixed = T),
             control = control.ergm(seed = 1))
sc.d1 = ergm(net ~ edges + mutual +
               gwidegree(decay = 1, fixed = T) + gwodegree(decay = 1, fixed = T) +
               gwesp(decay = 1, fixed = T) + gwdsp(decay = 1, fixed = T),
             control = control.ergm(seed = 1))
BIC(sc.l2, sc.d1)

mod10 = ergm(net ~ edges + mutual + nodeofactor("antinf") + nodeifactor("antinf") +
               nodematch("gruppo") +
               gwesp(decay = 1, fixed = T) + gwdsp(decay = 1, fixed = T),
             control = control.ergm(seed = 1))
summary(mod10)

mod11 = ergm(net ~ edges + mutual + nodeofactor("antinf") + nodeifactor("antinf") +
               nodematch("gruppo") +
               gwesp(decay = 1, fixed = T) + gwdsp(decay = 1, fixed = T) +
               gwidegree(decay = 1, fixed = T) + gwodegree(decay = 1, fixed = T),
             control = control.ergm(seed = 1))
summary(mod11)

mod12 = ergm(net ~ edges + mutual + nodeofactor("antinf") + nodematch("gruppo") +
               gwesp(decay = 1, fixed = T) + gwdsp(decay = 1, fixed = T) +
               gwidegree(decay = 1, fixed = T) + gwodegree(decay = 1, fixed = T),
             control = control.ergm(seed = 1))
summary(mod12)
exp(coef(mod12))

f.decay = function(d) as.formula(paste0(
  "net ~ edges + mutual + nodeofactor('antinf') + nodematch('gruppo') + ",
  "gwesp(decay = 1, fixed = T) + gwdsp(decay = 1, fixed = T) + ",
  "gwidegree(decay = ", d, ", fixed = T) + gwodegree(decay = ", d, ", fixed = T)"))
mod12.d05 = ergm(f.decay(0.5), control = control.ergm(seed = 1))
mod12.d2 = try(ergm(f.decay(2), control = control.ergm(seed = 1)))
mod12.d3 = try(ergm(f.decay(3), control = control.ergm(seed = 1)))
bic.d05 = BIC(mod12.d05)
decay.ok = c(d2 = !inherits(mod12.d2, "try-error"), d3 = !inherits(mod12.d3, "try-error"))
c(BIC.decay1 = BIC(mod12), BIC.decay05 = bic.d05)
decay.ok

png("output/fig_mcmc_%d.png", width = 2200, height = 1600, res = 200)
mcmc.diagnostics(mod12, which = "plots")
dev.off()

Ym = as_adjacency_matrix(g, sparse = F)
mut = which(Ym == 1 & t(Ym) == 1 & upper.tri(Ym), arr.ind = TRUE)
J = V(g)$gruppo == "J"
c(mutue = nrow(mut), con.un.antinfettivo = sum(J[mut[, 1]] | J[mut[, 2]]),
  tra.antinfettivi = sum(J[mut[, 1]] & J[mut[, 2]]))

# ---------------------------------------------------------------------
# SRG contro modello scelto: chi riproduce la rete?
# ---------------------------------------------------------------------
gruppo = as.integer(factor(V(g)$gruppo, levels = c("J", "C", "L", "N", "Altro")))
fnc = function(gs){
  c(reciprocita = reciprocity(gs),
    transitivita = transitivity(gs),
    sd.in = sd(degree(gs, mode = "in")),
    sd.out = sd(degree(gs, mode = "out")),
    assortativita = assortativity_nominal(gs, gruppo, directed = TRUE))
}
oss = fnc(g)
oss

pval = function(sim, obs) ifelse(obs >= mean(sim), mean(sim >= obs), mean(sim <= obs))
confronto = function(sim){
  data.frame(osservato = round(oss, 3), media.sim = round(colMeans(sim), 3),
             p.value = sapply(1:5, function(j) pval(sim[, j], oss[j])))
}
istogrammi = function(sim, file, titolo, quali = 1:5){
  nomi = c("reciprocità", "transitività", "sd grado entrante",
           "sd grado uscente", "assortatività per gruppo")
  png(file, width = 520 * length(quali), height = 620, res = 220)
  par(mfrow = c(1, length(quali)), mar = c(4, 2.5, 2.2, 0.5), oma = c(0, 0, 1.6, 0))
  for(j in quali){
    hist(sim[, j], breaks = 30, col = "lightgray", border = "white", main = nomi[j],
         xlim = range(c(sim[, j], oss[j])), xlab = "", ylab = "")
    abline(v = oss[j], col = "red", lwd = 2)
  }
  mtext(titolo, outer = TRUE, font = 2)
  dev.off()
}
B = 1000

sim = simulate(mod12, nsim = B, seed = 1)
null.distr = matrix(NA, B, 5)
for(b in 1:B){
  null.distr[b, ] = fnc(asIgraph(sim[[b]]))
}
confronto(null.distr)

nomi = c("reciprocità", "transitività", "sd grado entrante",
         "sd grado uscente", "assortatività per gruppo")
png("output/fig_gof.png", width = 2600, height = 620, res = 220)
par(mfrow = c(1, 5), mar = c(4, 2.5, 2.2, 0.5), oma = c(0, 0, 1.6, 0))
for(j in 1:5){
  hist(null.distr[, j], breaks = 30, col = "lightgray", border = "white", main = nomi[j],
       xlim = range(c(null.distr[, j], oss[j])), xlab = "", ylab = "")
  abline(v = oss[j], col = "red", lwd = 2)
}
mtext("Reti simulate dal modello finale e valore osservato (in rosso)", outer = TRUE, font = 2)
dev.off()

max.out = sapply(sim, function(xx) max(degree(asIgraph(xx), mode = "out")))
max(degree(g, mode = "out"))
summary(max.out)

sim = simulate(mod0, nsim = B, seed = 1)
sim.srg = matrix(NA, B, 5)
for(b in 1:B){
  sim.srg[b, ] = fnc(asIgraph(sim[[b]]))
}
confronto(sim.srg)
max.out.srg = sapply(sim, function(xx) max(degree(asIgraph(xx), mode = "out")))
summary(max.out.srg)

png("output/fig_srg_ergm.png", width = 2600, height = 1100, res = 220)
par(mfrow = c(2, 5), mar = c(2.2, 2.5, 2.2, 0.5), oma = c(0, 3.2, 0, 0))
for(riga in 1:2){
  sims = if(riga == 1) sim.srg else null.distr
  for(j in 1:5){
    hist(sims[, j], breaks = 30, col = c("gray75", "#8FB3C9")[riga], border = "white",
         main = if(riga == 1) nomi[j] else "", xlab = "", ylab = "",
         xlim = range(c(sim.srg[, j], null.distr[, j], oss[j])))
    abline(v = oss[j], col = "red", lwd = 2)
    if(j == 1) mtext(c("SRG", "ERGM scelto")[riga], side = 2, line = 3.4, font = 2, cex = 0.85)
  }
}
dev.off()

set.seed(2026)
p.MLE = mean(Y, na.rm = T)
p.MLE
log(p.MLE/(1 - p.MLE))

sim.brg = matrix(NA, B, 5)
for(b in 1:B){
  tmp = rbinom(n^2, 1, p.MLE)
  Y.sim = matrix(tmp, n, n)
  g.sim = graph_from_adjacency_matrix(Y.sim, diag = F)
  sim.brg[b, ] = fnc(g.sim)
}
confronto(sim.brg)
istogrammi(sim.brg, "output/fig_mc_brg.png",
           "Reti simulate da G(n, p) e valore osservato (in rosso)")

m = sum(Y, na.rm = TRUE)
m
sim.unif = matrix(NA, B, 5)
for(b in 1:B){
  ones = rep(1, m)
  zeros = rep(0, n*(n-1) - m)
  all = c(ones, zeros)
  Y.sim = matrix(0, n, n)
  Y.sim[row(Y.sim) != col(Y.sim)] = sample(all, n*(n-1), replace = F)
  g.sim = graph_from_adjacency_matrix(Y.sim, diag = F)
  sim.unif[b, ] = fnc(g.sim)
}
confronto(sim.unif)

# ---------------------------------------------------------------------
# Perché non gli altri modelli, e che cosa ci insegnano
# ---------------------------------------------------------------------
y = c(Y)
rowidx = c(row(Y))
colidx = c(col(Y))

mod = glm(y ~ factor(rowidx) + factor(colidx), family = "binomial")
logLik(mod)
sum(degree(g, mode = "out") == 0); sum(degree(g, mode = "in") == 0)

mu = mod$coefficients[1]
ai = c(0, mod$coefficients[2:n])
bj = c(0, mod$coefficients[(n+1):(2*n-1)])
eff = data.frame(nome = V(g)$nome, k.out = degree(g, mode = "out"), a = round(ai, 2),
                 k.in = degree(g, mode = "in"), b = round(bj, 2))
rownames(eff) = NULL
head(eff[order(-eff$a), c("nome", "k.out", "a")])
head(eff[order(-eff$b), c("nome", "k.in", "b")])

pij = mod$fitted.values

sim.nh = matrix(NA, B, 5)
for(b in 1:B){
  tmp = rbinom(n*(n-1), 1, pij)
  Y.sim = matrix(0, n, n)
  Y.sim[row(Y.sim) != col(Y.sim)] = tmp
  g.sim = graph_from_adjacency_matrix(Y.sim, diag = F)
  sim.nh[b, ] = fnc(g.sim)
}
confronto(sim.nh)
istogrammi(sim.nh, "output/fig_mc_nh.png",
           "Reti simulate dal grafo casuale non omogeneo")

aRect.fnc = function(Y, k){
  Y1 = matrix(c(0,1,1,0), 2, 2)
  Y2 = 1 - Y1
  n = nrow(Y)
  for(s in 1:k){
    ij = sample(1:n, 4, replace = F)
    rows = ij[1:2]
    cols = ij[3:4]
    Yij = Y[rows, cols]
    if(all(Yij == Y1)) Yij = Y2 else if(all(Yij == Y2)) Yij = Y1
    Y[rows, cols] = Yij
  }
  return(Y)
}

diag(Y) = 0
Y.sim = aRect.fnc(Y, 100000)
sum(Y != Y.sim)
sim.gradi = matrix(NA, B, 5)
for(b in 1:B){
  Y.sim = aRect.fnc(Y.sim, 10000)
  g.sim = graph_from_adjacency_matrix(Y.sim, diag = F)
  sim.gradi[b, ] = fnc(g.sim)
}
all(rowSums(Y.sim) == rowSums(Y))
all(colSums(Y.sim) == colSums(Y))
confronto(sim.gradi)
istogrammi(sim.gradi, "output/fig_mc_gradi.png",
           "Reti con gli stessi gradi della rete osservata", quali = c(1, 2, 5))

save(oss, sim.brg, sim.unif, sim.nh, sim.gradi, eff, file = "output/grafi_casuali.RData")

mod1 = ergm(net ~ edges + sender + receiver)
summary(mod1)
sum(is.infinite(coef(mod1)))
BIC(mod0, mod1)
AIC(mod0, mod1)

mod1.2 = ergm(net ~ edges + receiver)
summary(mod1.2)
sum(is.infinite(coef(mod1.2)))
AIC(mod0, mod1.2)
BIC(mod0, mod1.2)

mod2 = ergm(net ~ edges + sender + receiver + mutual,
            control = control.ergm(seed = 1, MCMLE.effectiveSize = NULL))
summary(mod2)
sum(is.infinite(coef(mod2)))
exp(coef(mod2)["mutual"])

sim = simulate(mod2, nsim = B, seed = 1)
sim.p1 = matrix(NA, B, 5)
for(b in 1:B){
  sim.p1[b, ] = fnc(asIgraph(sim[[b]]))
}
confronto(sim.p1)

mod4 = ergm(net ~ edges + mutual, control = control.ergm(seed = 1))
summary(mod4)
BIC(mod0, mod4)
AIC(mod0, mod4)
mcmc.diagnostics(mod4)

table(net %v% "gruppo")
mod5 = ergm(net ~ edges + mutual + nodefactor("gruppo") + nodematch("gruppo"),
            control = control.ergm(seed = 1))
summary(mod5)
mod6 = ergm(net ~ edges + mutual + nodeofactor("gruppo") + nodeifactor("gruppo") +
              nodematch("gruppo"), control = control.ergm(seed = 1))
summary(mod6)
mod7 = ergm(net ~ edges + mutual + nodeofactor("antinf") + nodeifactor("antinf") +
              nodematch("gruppo"), control = control.ergm(seed = 1))
summary(mod7)
BIC(mod4, mod5, mod6, mod7)
AIC(mod4, mod5, mod6, mod7)

sim = simulate(mod7, nsim = B, seed = 1)
sim.mod7 = matrix(NA, B, 5)
for(b in 1:B){
  sim.mod7[b, ] = fnc(asIgraph(sim[[b]]))
}
confronto(sim.mod7)

mod8 = try(ergm(net ~ edges + mutual + nodeofactor("antinf") + nodeifactor("antinf") +
                  nodematch("gruppo") + istar(2) + ostar(2) + triangle,
                control = control.ergm(seed = 1)))
mod9 = try(ergm(net ~ edges + mutual + nodeofactor("antinf") + nodeifactor("antinf") +
                  nodematch("gruppo") + istar(2) + ostar(2),
                control = control.ergm(seed = 1)))

mod9.mple = ergm(net ~ edges + mutual + nodeofactor("antinf") + nodeifactor("antinf") +
                   nodematch("gruppo") + istar(2) + ostar(2), estimate = "MPLE")
summary(mod9.mple)
traccia = simulate(mod9.mple, nsim = 300, seed = 1, output = "stats",
                   control = control.simulate.ergm(MCMC.burnin = 0, MCMC.interval = 2000))
traccia[c(1, 25, 50, 100, 300), "edges"]
png("output/fig_degenerazione.png", width = 1700, height = 950, res = 220)
par(mar = c(4.2, 4.5, 1, 1))
plot(2*(1:300), traccia[, "edges"], type = "l", lwd = 2, col = "#1F5F8B",
     ylim = c(0, max(traccia[, "edges"])),
     xlab = "passi della catena (migliaia)", ylab = "numero di archi")
abline(h = ecount(g), lty = 2, col = "red")
dev.off()

sim = simulate(sc.d1, nsim = B, seed = 1)
sim.sc = matrix(NA, B, 5)
for(b in 1:B){
  sim.sc[b, ] = fnc(asIgraph(sim[[b]]))
}
confronto(sim.sc)

BIC(mod0, mod4, mod5, mod6, mod7, mod10, mod11, mod12)
AIC(mod0, mod4, mod5, mod6, mod7, mod10, mod11, mod12)

save(mod0, mod1, mod1.2, mod2, sim.p1, mod4, mod5, mod6, mod7,
     mod9.mple, sc.l2, sc.d1, mod10, mod11, mod12, traccia, oss, null.distr, max.out,
     sim.mod7, sim.sc, sim.srg, max.out.srg, bic.d05, decay.ok,
     file = "output/ergm.RData")


#======================================================================
#  Modelli a variabili latenti
#======================================================================

# ---------------------------------------------------------------------
# SBM: quattro blocchi di ruolo
# ---------------------------------------------------------------------
set.seed(1)

Y = as_adjacency_matrix(g, sparse = F)
diag(Y) = NA

plotMyMatrix(Y, dimLabels = list(row = "perpetratore", col = "vittima"))

sbm1 = estimateSimpleSBM(Y, "bernoulli", dimLabels = "farmaco",
                         estimOptions = list(verbosity = 1, plot = FALSE))
sbm1
sbm1$nbBlocks
round(sbm1$blockProp, 3)
round(sbm1$connectParam$mean, 3)

sbm1$storedModels
png("output/fig_sbm_icl.png", width = 1200, height = 900, res = 220)
par(mar = c(4.2, 4.5, 1, 1))
plot(sbm1$storedModels$nbBlocks, sbm1$storedModels$ICL, type = "b", pch = 19,
     xlab = "numero di blocchi Q", ylab = "ICL")
abline(v = sbm1$nbBlocks, lty = 2, col = "red")
dev.off()

png("output/fig_sbm_dati.png", width = 1300, height = 1200, res = 220)
print(plot(sbm1, type = "data"))
dev.off()
png("output/fig_sbm_atteso.png", width = 1300, height = 1200, res = 220)
print(plot(sbm1, type = "expected"))
dev.off()
png("output/fig_sbm_meso.png", width = 1300, height = 1200, res = 220)
print(plot(sbm1, type = "meso"))
dev.off()

blocco = sbm1$memberships
table(blocco)

k.out = degree(g, mode = "out"); k.in = degree(g, mode = "in")
for(q in 1:sbm1$nbBlocks){
  nomi = V(g)$nome[blocco == q]
  ord = order(-(k.out + k.in)[blocco == q])
  cat("Blocco", q, ":", paste(head(nomi[ord], 10), collapse = ", "), "\n")
}

colori.b = c("#C0392B", "#D68910", "#7F8C8D", "#2471A3", "#7D3C98", "#27AE60")
png("output/fig_sbm_rete.png", width = 1700, height = 1500, res = 220)
par(mar = c(0, 0, 0, 0))
plot(g, layout = layout_with_fr(g, niter = 2000),
     vertex.color = colori.b[blocco], vertex.frame.color = "white",
     vertex.size = 3 + 1.2 * sqrt(degree(g)),
     vertex.label = ifelse(degree(g) >= 15, V(g)$nome, NA),
     vertex.label.cex = 0.7, vertex.label.color = "black", vertex.label.family = "sans",
     edge.arrow.size = 0.2, edge.color = "gray80")
legend("topleft", legend = paste("blocco", 1:sbm1$nbBlocks),
       pt.bg = colori.b[1:sbm1$nbBlocks], pch = 21, col = "white", pt.cex = 1.8, bty = "n")
dev.off()

gruppo = factor(V(g)$gruppo, levels = c("J", "C", "L", "N", "Altro"))
table(blocco, gruppo)
tapply(k.out, blocco, summary)
tapply(k.in, blocco, summary)

# ---------------------------------------------------------------------
# Chi c'è nei blocchi
# ---------------------------------------------------------------------
indice.fda = c(Midazolam = "substrato", Repaglinide = "substrato", Omeprazole = "substrato",
               Gemfibrozil = "inibitore", Fluconazole = "inibitore",
               Clarithromycin = "inibitore", Itraconazole = "inibitore",
               Erythromycin = "inibitore", Verapamil = "inibitore",
               Carbamazepine = "induttore", Phenytoin = "induttore",
               Rifampicin = "induttore")

caratterizza = function(g, cl, S = NULL, quanti = 5) {
  nome = V(g)$nome
  k.out = degree(g, mode = "out"); k.in = degree(g, mode = "in")
  ends.g = ends(g, E(g), names = FALSE)
  induz = E(g)$effetto == "riduzione AUC"
  forte = E(g)$intensita == "forte"
  out = lapply(sort(unique(cl)), function(q) {
    dentro = which(cl == q)
    ord = dentro[order(-(k.out + k.in)[dentro])]
    da.q = ends.g[, 1] %in% dentro
    a.q = ends.g[, 2] %in% dentro
    sg = sort(table(V(g)$sottogruppo[dentro]), decreasing = TRUE)
    gr = table(factor(V(g)$gruppo[dentro], levels = c("J", "C", "L", "N", "Altro")))
    idx = nome[dentro][nome[dentro] %in% names(indice.fda)]
    data.frame(
      gruppo = q, n = length(dentro),
      principali = paste(head(nome[ord], quanti), collapse = ", "),
      atc = paste(paste(names(gr)[gr > 0], gr[gr > 0]), collapse = ", "),
      sottogruppi = paste(paste0(names(sg)[1:min(2, length(sg))], " (", sg[1:min(2, length(sg))], ")"),
                          collapse = ", "),
      k.out = mean(k.out[dentro]), k.in = mean(k.in[dentro]),
      archi.out = sum(da.q), induz.out = if (sum(da.q)) mean(induz[da.q]) else NA,
      forte.out = if (sum(da.q)) mean(forte[da.q]) else NA,
      archi.in = sum(a.q), induz.in = if (sum(a.q)) mean(induz[a.q]) else NA,
      interni = sum(da.q & a.q),
      indice = paste(idx, collapse = ", "),
      studi.perp = if (is.null(S)) NA else mean(rowSums(S)[dentro]),
      studi.vitt = if (is.null(S)) NA else mean(colSums(S)[dentro]),
      stringsAsFactors = FALSE)
  })
  do.call(rbind, out)
}

coppie.studiate = function(g, studi) {
  id = V(g)$name
  s = studi[studi$perpetratore %in% id & studi$vittima %in% id, ]
  S = matrix(0, length(id), length(id), dimnames = list(id, id))
  S[cbind(s$perpetratore, s$vittima)] = 1
  S
}

S = coppie.studiate(g, studi)
car.sbm = caratterizza(g, blocco, S)
car.sbm
sapply(c(Rifampicin = "Rifampicin", Ketoconazole = "Ketoconazole"), function(x)
  table(factor(E(g)[.from(which(V(g)$nome == x))]$effetto, levels = c("aumento AUC", "riduzione AUC"))))

el = as_edgelist(g, names = FALSE)
archi.sbm = table(perpetratore = factor(blocco[el[, 1]], levels = 1:sbm1$nbBlocks),
                  vittima = factor(blocco[el[, 2]], levels = 1:sbm1$nbBlocks))
archi.sbm

save(sbm1, blocco, car.sbm, archi.sbm, file = "output/sbm.RData")

# ---------------------------------------------------------------------
# DLSM: i farmaci in uno spazio latente
# ---------------------------------------------------------------------
set.seed(1)

Y = as_adjacency_matrix(g, sparse = F)
net = network(Y, directed = TRUE)
nome = V(g)$nome
k.out = degree(g, mode = "out"); k.in = degree(g, mode = "in")

mod2 = ergmm(net ~ euclidean(d = 2), verbose = FALSE, seed = 2)
summary(mod2)

png("output/fig_dlsm_mcmc_%d.png", width = 1600, height = 1400, res = 200)
mcmc.diagnostics(mod2)
dev.off()

mod3 = ergmm(net ~ euclidean(d = 3), verbose = FALSE, seed = 2)

bic.dlsm = c(d2 = bic.ergmm(mod2)$overall, d3 = bic.ergmm(mod3)$overall)
bic.dlsm

Z2 = mod2$mkl$Z
D = as.matrix(dist(Z2))
vicinanza = function(quali) {
  dentro = D[quali, quali]; fuori = D[quali, !quali]
  c(n = sum(quali), dentro = mean(dentro[upper.tri(dentro)]), verso.altri = mean(fuori))
}
gruppi.vic = list(
  "antiretrovirali (J05)" = V(g)$sottogruppo == "J05",
  "antimicotici azolici (J02)" = V(g)$sottogruppo == "J02",
  "statine e ipolipemizzanti (C10)" = V(g)$sottogruppo == "C10")
vic = t(sapply(gruppi.vic, vicinanza))
round(vic, 2)
mean(D[upper.tri(D)])

rit = which(nome == "Ritonavir"); ket = which(nome == "Ketoconazole")
vicini.rit = nome[D[rit, ] < 0.25]
vicini.ket = nome[D[ket, ] < 0.2]
vicini.rit
vicini.ket

singoli = c("Rifampicin", "Fluconazole", "Itraconazole", "Verapamil", "Diltiazem",
            "Dronedarone", "Digoxin", "Simvastatin", "Atorvastatin", "Rosuvastatin", "Carbamazepine",
            "Phenytoin", "St. John's Wort", "Gemfibrozil", "Repaglinide", "Metformin", "Raltegravir")
disegna.spazio = function(Z, file, titolo, gruppi = list()) {
  png(file, width = 1700, height = 1500, res = 220)
  par(mar = c(0.5, 0.5, 2, 0.5))
  plot(Z, type = "n", asp = 1, axes = FALSE, xlab = "", ylab = "", main = titolo)
  el = as_edgelist(g, names = FALSE)
  arrows(Z[el[, 1], 1], Z[el[, 1], 2], Z[el[, 2], 1], Z[el[, 2], 2],
         length = 0.04, col = rgb(0, 0, 0, 0.07))
  for (gr in gruppi) {
    centro = colMeans(Z[gr$chi, , drop = FALSE])
    symbols(centro[1], centro[2], circles = gr$raggio, inches = FALSE, add = TRUE,
            fg = "gray30", lty = 2)
    text(centro[1] + 1.3 * gr$raggio * cospi(gr$angolo / 180),
         centro[2] + 1.3 * gr$raggio * sinpi(gr$angolo / 180), gr$testo,
         cex = 1, font = 2, col = "gray20")
  }
  points(Z, pch = 21, bg = colori[V(g)$gruppo], col = "white",
         cex = 0.7 + 0.35 * sqrt(k.out + k.in))
  qui = nome %in% singoli
  text(Z[qui, ], nome[qui], cex = 0.55, pos = 3, offset = 0.35)
  legend("bottomleft", legend = etichette[names(colori)],
         pt.bg = colori, pch = 21, col = "white", pt.cex = 1.5, bty = "n", cex = 0.7)
  dev.off()
}
disegna.spazio(Z2, "output/fig_dlsm_spazio.png", "DLSM, d = 2",
               gruppi = list(
                 list(chi = nome %in% vicini.rit, raggio = 0.22, testo = "A", angolo = 135),
                 list(chi = nome %in% vicini.ket, raggio = 0.15, testo = "B", angolo = 180)))

# ---------------------------------------------------------------------
# DLSM: la distanza è simmetrica, la nostra rete no
# ---------------------------------------------------------------------
gruppo = factor(V(g)$gruppo)
fnc = function(ig) c(reciprocita = reciprocity(ig), transitivita = transitivity(ig),
                     sd.in = sd(degree(ig, mode = "in")), sd.out = sd(degree(ig, mode = "out")),
                     assortativita = assortativity_nominal(ig, gruppo, directed = TRUE),
                     max.out = max(degree(ig, mode = "out")))
oss = fnc(g)
pval = function(sim, obs) ifelse(obs >= mean(sim), mean(sim >= obs), mean(sim <= obs))
confronto = function(sim)
  data.frame(osservato = round(oss, 3), media.sim = round(colMeans(sim), 3),
             p.value = sapply(seq_along(oss), function(j) pval(sim[, j], oss[j])))
simula = function(m, B = 500) {
  set.seed(1)
  sim = simulate(m, nsim = B)
  lapply(sim$networks, function(x)
    graph_from_adjacency_matrix(as.matrix.network(x), mode = "directed"))
}

sim2 = simula(mod2)
gof2 = t(sapply(sim2, fnc))
confronto(gof2)

rif = which(nome == "Rifampicin")
c(oss.out = k.out[rif], oss.in = k.in[rif],
  sim.out = mean(sapply(sim2, function(x) degree(x, rif, mode = "out"))),
  sim.in = mean(sapply(sim2, function(x) degree(x, rif, mode = "in"))))

save(mod2, mod3, bic.dlsm, gof2, vic, vicini.rit, vicini.ket, oss,
     file = "output/dlsm.RData")


#======================================================================
#  I problemi della nostra rete
#======================================================================

# ---------------------------------------------------------------------
# Uno zero non è un'assenza di interazione
# ---------------------------------------------------------------------
id = V(g)$name
nome = V(g)$nome
gruppo = V(g)$gruppo
n = vcount(g)
Y = as_adjacency_matrix(g, sparse = F)[id, id]

s = studi[studi$perpetratore %in% id & studi$vittima %in% id, ]
S = matrix(0, n, n, dimnames = list(id, id))
S[cbind(s$perpetratore, s$vittima)] = 1
all(Y <= S)

fuori = row(Y) != col(Y)
c(coppie = n * (n - 1), studiate = sum(S), quota = mean(S[fuori]))
sum(Y) / sum(S)

zeri = Y == 0 & fuori
c(zeri = sum(zeri), studiati = sum(zeri & S == 1), non.studiati = sum(zeri & S == 0))
mean(S[zeri] == 0)

sup = upper.tri(S)
table(versi.studiati = (S + t(S))[sup])

asim = Y == 1 & t(Y) == 0
c(archi.asimmetrici = sum(asim),
  inverso.studiato = sum(asim & t(S) == 1),
  inverso.mai.studiato = sum(asim & t(S) == 0))

entrambi = S == 1 & t(S) == 1
rec = c(tutte = reciprocity(g),
        studiate.nei.due.versi = sum(Y * t(Y)) / sum(Y * entrambi))
rec

stesso = outer(gruppo, gruppo, "==")
omof = c(studiate.stesso = mean(S[stesso & fuori]), studiate.diverso = mean(S[!stesso & fuori]),
         rilevanti.stesso = mean(Y[stesso & S == 1]), rilevanti.diverso = mean(Y[!stesso & S == 1]))
round(omof, 3)
JJ = outer(gruppo == "J", gruppo == "J")
c(studiate.JJ = mean(S[JJ & fuori]), rilevanti.JJ = mean(Y[JJ & S == 1]))

# ---------------------------------------------------------------------
# I gradi misurano soprattutto quanto un farmaco è stato studiato
# ---------------------------------------------------------------------
st.out = rowSums(S); st.in = colSums(S)
k.out = rowSums(Y); k.in = colSums(Y)
cor.studi = c(out = cor(st.out, k.out), in. = cor(st.in, k.in))
cor.studi

perp = data.frame(nome, gruppo, studi = st.out, archi = k.out,
                  resa = round(k.out / st.out, 2))[order(-st.out), ]
vitt = data.frame(nome, gruppo, studi = st.in, archi = k.in,
                  resa = round(k.in / st.in, 2))[order(-st.in), ]
head(perp, 10)
head(vitt, 10)
c(perp10 = sum(head(perp$studi, 10)) / sum(S), vitt10 = sum(head(vitt$studi, 10)) / sum(S))

resa.perp = tapply(s$rilevante, gruppo[match(s$perpetratore, id)], mean)
resa.vitt = tapply(s$rilevante, gruppo[match(s$vittima, id)], mean)
round(rbind(perpetratore = resa.perp, vittima = resa.vitt), 2)

tipo.indice = ifelse(nome %in% names(indice.fda), indice.fda[nome], "no")
table(tipo.indice)
ind.perp = tipo.indice %in% c("inibitore", "induttore")
c(farmaci = sum(ind.perp), quota.archi.uscenti = sum(k.out[ind.perp]) / sum(Y),
  quota.studi = sum(st.out[ind.perp]) / sum(S))

png("output/fig_studi_gradi.png", width = 2400, height = 1050, res = 220)
par(mfrow = c(1, 2), mar = c(4.2, 4.2, 2.2, 1))
etich = function(x, y, quali)
  text(x[quali], y[quali], nome[quali], cex = 0.62,
       pos = ifelse(x[quali] > 0.7 * max(x), 2, 4))
plot(st.out, k.out, pch = 21, bg = colori[gruppo], col = "white", cex = 1.4,
     xlab = "studi come perpetratore", ylab = "grado uscente (effetti rilevanti)",
     main = paste0("Perpetratori (correlazione ", round(cor.studi[1], 2), ")"))
abline(0, 1, lty = 2, col = "gray50")
etich(st.out, k.out, order(-st.out)[1:6])
plot(st.in, k.in, pch = 21, bg = colori[gruppo], col = "white", cex = 1.4,
     xlab = "studi come vittima", ylab = "grado entrante (effetti rilevanti)",
     main = paste0("Vittime (correlazione ", round(cor.studi[2], 2), ")"))
abline(0, 1, lty = 2, col = "gray50")
etich(st.in, k.in, order(-st.in)[1:6])
legend("topleft", legend = names(colori), pt.bg = colori, pch = 21, col = "white",
       pt.cex = 1.4, bty = "n", cex = 0.8)
dev.off()

save(S, s, rec, omof, cor.studi, perp, vitt, resa.perp, resa.vitt, tipo.indice,
     file = "output/disegno.RData")
