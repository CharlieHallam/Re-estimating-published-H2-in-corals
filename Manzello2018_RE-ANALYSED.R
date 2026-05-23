rm(list = ls())

##PACKAGES ----
library(MCMCglmm)
library(tidyverse)

##TASK1: DATA IMPORT ----
load("Data/clones_meta_me6.RData")

# Create Location variables
me6$Locale <- as.character(me6$Location)
me6 <- me6 %>%
  mutate(
    GeogLoc = substr(Locale, 1, 2),
    InOffShore = substr(Locale, 3, 3),
    Site = substr(Locale, 4, 4)
  )
me6$GeogLoc <- as.factor(me6$GeogLoc)
me6$InOffShore <- as.factor(me6$InOffShore)
me6$Site <- as.factor(me6$Site)

##TASK2: MODEL FITTING ----
# Both models use Location as fixed effect and cn (genet ID) as random effect
# Matching Bairos-Novak model: trait ~ Location + (1|cn)


prior_ord <- list(R = list(V = 1, fix = 1),
                  G = list(G1 = list(V = 1, nu = 0.002,
                                     alpha.mu = 0, alpha.V = 1000)))

prior <- list(R = list(V = 1, nu = 0.002),
              G = list(G1 = list(V = 1, nu = 0.002, alpha.mu = 0, alpha.V = 1000)))


#Model 1 - Bleaching ordinal score (Bairos-Novak H2 = 0.93)
mc_bleach <- MCMCglmm(bleach ~ Location, random = ~cn,
                      family = "ordinal",
                      prior = prior_ord,
                      data = me6,
                      nitt = 155000, thin = 50, burnin = 10000,
                      verbose = FALSE)


# Model 2 - Clade D proportion (Bairos-Novak H2 = 0.73)
mcd <- MCMCglmm(asin(sqrt(fracD)) ~ Location, random = ~cn,
                data = me6, prior = prior,
                nitt = 155000, thin = 50, burnin = 10000,
                verbose = FALSE)

##TASK3: HERITABILITY CALCULATIONS ----
# VG = cn variance (among-genet variance)
# VP_uncorrected = VG + VResidual (what Manzello/Bairos-Novak reported)
# VP_corrected = VP_uncorrected + VF (de Villemereuil correction)
# VF = variance explained by Location fixed effect

calc_H2_manzello <- function(model){
  VG <- mean(model$VCV[, 'cn'])
  VP_uncorrected <- mean(rowSums(model$VCV))
  VF <- var(as.vector(predict(model)))
  VP_corrected <- VP_uncorrected + VF
  h2_unc <- VG / VP_uncorrected
  h2_cor <- VG / VP_corrected
  CI_unc <- HPDinterval(model$VCV[,'cn'] / rowSums(model$VCV))
  CI_cor <- HPDinterval(model$VCV[,'cn'] / (rowSums(model$VCV) + VF))
  data.frame(
    H2_uncorrected = round(h2_unc, 3),
    CI_lower_uncorrected = round(CI_unc[1], 3),
    CI_upper_uncorrected = round(CI_unc[2], 3),
    H2_corrected = round(h2_cor, 3),
    CI_lower_corrected = round(CI_cor[1], 3),
    CI_upper_corrected = round(CI_cor[2], 3),
    VF_absolute = round(VF, 3),
    VF_VP_ratio = round(VF / VP_uncorrected, 3)
  )
}

##TASK4: RESULTS SUMMARY ----
results_Manzello <- rbind(
  data.frame(Trait = "Bleaching ordinal score", Published_H2 = 0.93, calc_H2_manzello(mc_bleach)),
  data.frame(Trait = "Clade D proportion", Published_H2 = 0.73, calc_H2_manzello(mcd))
)

print(results_Manzello)

