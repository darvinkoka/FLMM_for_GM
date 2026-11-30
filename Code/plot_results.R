rm(list = ls()); graphics.off(); cat("\014")
setwd("~/Documents/PhD/PROJECTS/FLMM_for_GM")
source("Code/utils_flmm.R")
library(fda)
library(refund)
library(mgcv)
library(lme4)


## 1. DATI E COVARIATE
ITA18  <- read.csv("Data/ITA18_source-path.csv")
Params <- readRDS("Data/Params.RData")
T.emp  <- Params$Periods
tt     <- log10(T.emp)
nT     <- length(T.emp)

xlist <- build_xlist_fda(ITA18, T.emp, Params$Mh, Params$Mref, Params$h)
Y     <- as.matrix(ITA18[, grep("^log", names(ITA18))])     # registrazioni x periodi
n     <- nrow(Y)
Xl    <- lapply(xlist, function(x) if (is.fd(x)) t(eval.fd(tt, x)) else matrix(x, n, nT))
names(Xl) <- paste0("x", seq_along(Xl))                     # x1 = intercetta (colonna di 1)


## 2. MODELLI SALVATI 
fit.lmer <- readRDS("Results/fit_lmer.RData")   # lista di lmer, uno per periodo
fit.famm <- readRDS("Results/famm.RData")


## 3. LMM SCALARE
B.lmer  <- t(sapply(fit.lmer, fixef))                              # periodi x 9
SE.lmer <- t(sapply(fit.lmer, function(m) sqrt(diag(vcov(m)))))
SD.lmer <- t(sapply(fit.lmer, function(m) {
  re <- ranef(m)
  c(dS2S = sd(re$Station[, 1]),
    dB   = sd(re$Event[, 1]),
    dWS  = sd(resid(m)),
    dL2L = sd(re$Source[, 1]))
}))


## 4. FAMM
coef.famm  <- coef(fit.famm, n1 = 100)$smterms[1:9]
intercetta <- fit.famm$coefficients["(Intercept)"]
names(coef.famm)
beta.griglia <- lapply(1:9, function(j) list(
  x       = coef.famm[[j]]$x,                               # log10 T
  periodi = 10^coef.famm[[j]]$x,
  stima   = coef.famm[[j]]$coef$value + (j == 1) * intercetta,
  se      = coef.famm[[j]]$coef$se))

beta.periodi <- sapply(beta.griglia, function(b) approx(b$x, b$stima, xout = tt)$y)
pdf("Results/beta_famm_vs_lmm.pdf", width = 12, height = 10)
par(mfrow = c(3, 3))
for (j in 1:9) {
  periodi  <- beta.griglia[[j]]$periodi
  stima    <- beta.griglia[[j]]$stima
  famm.inf <- stima - 2 * beta.griglia[[j]]$se
  famm.sup <- stima + 2 * beta.griglia[[j]]$se
  lmm.inf  <- B.lmer[, j] - 2 * SE.lmer[, j]
  lmm.sup  <- B.lmer[, j] + 2 * SE.lmer[, j]
  
  plot(periodi, stima, type = "n", log = "x",
       ylim = range(famm.inf, famm.sup, lmm.inf, lmm.sup),
       xlab = "T [s]", ylab = "", main = paste0("beta ", j - 1, " (", names(Xl)[j], ")"))
  grid()
  abline(h = 0, lty = 3)
  
  polygon(c(periodi, rev(periodi)), c(famm.inf, rev(famm.sup)),
          col = adjustcolor("blue", 0.2), border = NA)
  lines(periodi, stima, col = "blue", lwd = 2)
  
  arrows(T.emp, lmm.inf, T.emp, lmm.sup, length = 0, col = "red")
  points(T.emp, B.lmer[, j], pch = 16, cex = 0.6, col = "red")
  
  if (j == 1) legend("topright", c("FAMM", "LMM"), col = c("blue", "red"),
                     lwd = c(2, NA), pch = c(NA, 16), bty = "n")
}
dev.off()


## 5. FAMM
termini <- predict(fit.famm, type = "terms", block.size = 1000)  # block.size basso per la memoria
print(names(termini))                                            # ogni grep sotto deve trovarne uno solo

S  <- termini[[grep("Station", names(termini))]][!duplicated(ITA18$Station), ]      # un valore per stazione
E  <- termini[[grep("Event",   names(termini))]][!duplicated(ITA18$event), ]        # un valore per evento
L  <- termini[[grep("Source",  names(termini))]][!duplicated(ITA18$source_term), ]  # un valore per sorgente
W  <- termini[[grep("res",     names(termini))]]                 # parte smooth della singola curva
WS <- W + residuals(fit.famm)                                    # within-site = W + rumore bianco

sd.famm <- cbind(dS2S = apply(S,  2, sd),
                 dB   = apply(E,  2, sd),
                 dWS  = apply(WS, 2, sd),
                 dL2L = apply(L,  2, sd))

pdf("Results/sd_componenti.pdf", width = 10, height = 8)
par(mfrow = c(2, 2))
for (comp in colnames(SD.lmer)) {
  plot(T.emp, sd.famm[, comp], type = "l", lwd = 2, col = "blue", log = "x",
       ylim = c(0, max(sd.famm[, comp], SD.lmer[, comp])),
       xlab = "T [s]", ylab = "sd", main = comp)
  points(T.emp, SD.lmer[, comp], pch = 16, col = "red")
  grid()
  if (comp == "dS2S") legend("bottomleft", c("FAMM", "LMM"), col = c("blue", "red"),
                             lwd = c(2, NA), pch = c(NA, 16), bty = "n")
}
dev.off()


## 6. RESIDUI MARGINALI
parte.fissa.lmm  <- matrix(0, n, nT)
parte.fissa.famm <- matrix(0, n, nT)
for (j in 1:9) {
  parte.fissa.lmm  <- parte.fissa.lmm  + Xl[[j]] * matrix(B.lmer[, j],       n, nT, byrow = TRUE)
  parte.fissa.famm <- parte.fissa.famm + Xl[[j]] * matrix(beta.periodi[, j], n, nT, byrow = TRUE)
}
res.lmm  <- Y - parte.fissa.lmm
res.famm <- Y - parte.fissa.famm


## PLOT 3
pdf("Results/residui_marginali.pdf", width = 12, height = 5)
par(mfrow = c(1, 2))

media.lmm  <- colMeans(res.lmm)
media.famm <- colMeans(res.famm)
plot(T.emp, media.lmm, type = "n", log = "x", ylim = range(media.lmm, media.famm, 0),
     xlab = "T [s]", ylab = "media", main = "Residuo marginale medio")
grid(); abline(h = 0, lty = 3)
lines(T.emp, media.lmm,  col = "red",  lwd = 2)
lines(T.emp, media.famm, col = "blue", lwd = 2)
legend("topright", c("FAMM", "LMM"), col = c("blue", "red"), lwd = 2, bty = "n")

scarto   <- parte.fissa.famm - parte.fissa.lmm
quantili <- apply(scarto, 2, quantile, probs = c(0.1, 0.5, 0.9))
plot(T.emp, quantili[2, ], type = "n", log = "x", ylim = range(quantili, 0),
     xlab = "T [s]", ylab = "FAMM - LMM", main = "Parte fissa: mediana e 10-90%")
grid(); abline(h = 0, lty = 3)
polygon(c(T.emp, rev(T.emp)), c(quantili[1, ], rev(quantili[3, ])),
        col = adjustcolor("blue", 0.2), border = NA)
lines(T.emp, quantili[2, ], col = "blue", lwd = 2)
dev.off()
