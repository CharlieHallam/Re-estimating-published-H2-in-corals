rm(list = ls())

##PACKAGES ----
library(MCMCglmm)
library(tidyverse)

##TASK1: DATA IMPORT AND CLEANING ----
# Larval volume
larvalv <- read.csv("Data/Zhang/LarvalVolume.csv")
larvalv$Day <- as.factor(larvalv$Day)
larvalv$Family <- as.factor(larvalv$Family)
larvalv$Volume <- (4/3) * pi * (0.5 * larvalv$Length) * (0.5 * larvalv$Width)^2

# Zoox density - daily release (control)
zooxdaily <- read.csv("Data/Zhang/ZooxDailyRls.csv")
zooxdaily$Day <- as.factor(zooxdaily$Day)
zooxdaily$Family <- as.factor(zooxdaily$Family)
zooxdaily <- zooxdaily[-c(64, 74), ]
zooxdaily$Log <- log(zooxdaily$Zoox.Lar)

# Protein - daily release (control)
prdaily <- read.csv("Data/Zhang/PrtDailyRls.csv")
prdaily$Day <- as.factor(prdaily$Day)
prdaily$Family <- as.factor(prdaily$Family)
prdaily <- prdaily[-c(64, 74), ]

# Zoox density - heat experiment
zooxexp <- read.csv("Data/Zhang/ZooxExp.csv")
zooxexp$Family <- as.factor(zooxexp$Family)
zooxexp$Trmt <- as.factor(zooxexp$Trmt)

# Protein - heat experiment
prexp <- read.csv("Data/Zhang/PrtExp.csv")
prexp$Family <- as.factor(prexp$Family)
prexp$Trmt <- as.factor(prexp$Trmt)
prexp$Log <- log(prexp$`Prt.Lar`)

##TASK2: MODEL FITTING ----
prior1 <- list(R = list(V = 1, nu = 0.002),
               G = list(G1 = list(V = 1, nu = 0.002)))

prior2 <- list(R = list(V = 1, nu = 0.002),
               G = list(G1 = list(V = 1, nu = 0.002),
                        G2 = list(V = 1, nu = 0.002)))

# Note: Larval volume excluded - original model used us(1+Day.num):Family 
# (unstructured covariance matrix) which could not be reliably replicated 
# with simplified random effects structure. H² underestimated (0.29 vs 0.70).

# Model 1 - Zoox density control (H2 = 0.45)
m_zoox_ctrl <- MCMCglmm(Log ~ Origin,
                        random = ~Family + Day,
                        data = zooxdaily, prior = prior2,
                        nitt = 1060000, burnin = 105000, thin = 100,
                        verbose = FALSE)

# Model 2 - Protein control (H2 = 0.60)
m_prt_ctrl <- MCMCglmm(`Prt.Lar` ~ Origin,
                       random = ~Family + Day,
                       data = prdaily, prior = prior2,
                       nitt = 1060000, burnin = 105000, thin = 100,
                       verbose = FALSE)

# Model 3 - Zoox density heat (H2 = 0.22)
zooxexp$Log <- log(zooxexp$Zoox.Lar)

m_zoox_heat <- MCMCglmm(Log ~ Trmt * Origin,
                        random = ~Family,
                        data = zooxexp, prior = prior1,
                        nitt = 1060000, burnin = 105000, thin = 100,
                        verbose = FALSE)

# Model 4 - Protein heat (H2 = 0.62)
m_prt_heat <- MCMCglmm(Log ~ Trmt * Origin,
                       random = ~Family,
                       data = prexp, prior = prior1,
                       nitt = 1060000, burnin = 105000, thin = 100,
                       verbose = FALSE)

##TASK3: HERITABILITY CALCULATIONS ----
calc_H2 <- function(model, genetic_effect = "Family"){
  VG <- mean(model$VCV[, genetic_effect])
  VP_uncorrected <- mean(rowSums(model$VCV))
  VF <- var(as.vector(predict(model)))
  VP_corrected <- VP_uncorrected + VF
  h2_unc <- VG / VP_uncorrected
  h2_cor <- VG / VP_corrected
  CI_unc <- HPDinterval(model$VCV[, genetic_effect] / rowSums(model$VCV))
  CI_cor <- HPDinterval(model$VCV[, genetic_effect] / (rowSums(model$VCV) + VF))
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
results_Zhang <- rbind(
  data.frame(Trait = "Bleaching (control)", Published_H2 = 0.45, calc_H2(m_zoox_ctrl)),
  data.frame(Trait = "Nutrient_content (control)", Published_H2 = 0.60, calc_H2(m_prt_ctrl)),
  data.frame(Trait = "Bleaching (test)", Published_H2 = 0.22, calc_H2(m_zoox_heat)),
  data.frame(Trait = "Nutrient_content (test)", Published_H2 = 0.62, calc_H2(m_prt_heat))
)

print(results_Zhang)
#Both absolute VF for Bleaching (test) and Nutrient_content (test) are the same
#However 

