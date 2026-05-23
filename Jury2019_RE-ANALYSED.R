rm(list = ls())

##PACKAGES ----
library(lme4)
library(tidyverse)
library(merDeriv)
library(MASS)

##TASK1: DATA IMPORT AND CLEANING ----
source("Exploratory_R/CoralFunctions.R")

juryDT <- read.csv("Data/Jury_2019_563_raw.csv") |>
  dplyr::filter(!is.na(Growth.Rate))

##TASK2: MODEL FITTING AND HERITABILITY CALCULATIONS ----
# Model: lmer(Growth.Rate ~ pH.tank + (1|Colony))
# pH.tank is fixed effect — VF captures variance explained by pH treatment
# Colony is random effect — VG = among-colony variance (broad-sense H²)
# VP_uncorrected = VColony + VResidual (what Jury/Bairos-Novak reported)
# VP_corrected = VP_uncorrected + VF (de Villemereuil correction)
# CIs from REML-MVN sampling via lachlan_remlmvn (merDeriv works for lmer)
# Note: Jury reported H² for 8 species - loop fits model per species

results_Jury <- data.frame()

for(sp in unique(juryDT$Species)){
  
  # Baseline model with pH as fixed effect
  lm_base <- lmer(Growth.Rate ~ pH.tank + (1|Colony),
                  data = filter(juryDT, Species == sp))
  
  # VF from fixed effect predictions
  VF <- var(predict(lm_base, re.form = NA))
  
  # REML-MVN sampling for CIs
  result <- lachlan_remlmvn(data = filter(juryDT, Species == sp),
                             trait = "Growth.Rate",
                             randomeffect = "Colony",
                             model = lm_base,
                             Nsamples = 10000,
                             seed = 333)
  
  # Extract variance components
  VC <- as.data.frame(VarCorr(lm_base))
  VG <- VC[VC$grp == "Colony", "vcov"]
  VP_uncorrected <- sum(VC$vcov)
  VP_corrected <- VP_uncorrected + VF
  
  # Point estimates
  h2_uncorrected <- VG / VP_uncorrected
  h2_corrected <- VG / VP_corrected
  
  # CIs from REML-MVN samples
  samples <- result$remlmvnSamples
  CI_uncorrected <- quantile(samples$H2_samples, c(0.025, 0.975), na.rm = TRUE)
  CI_corrected <- quantile(samples$Colony / (samples$VP_samples + VF),
                           c(0.025, 0.975), na.rm = TRUE)
  
  published_H2 <- data.frame(
    Species = c("M Flab", "P Dam", "M Cap", "P Com", "P Lob", "P mea", "P ev", "M Pat"),
    Trait = rep("Calcification rate", 8),
    Published_H2 = c(0.44, 0.58, 0.52, 0.61, 0.39, 0.55, 0.32, 0.36)
  )
  pub <- published_H2[published_H2$Species == sp, ]
  
  results_Jury <- rbind(results_Jury, data.frame(
    Species = sp,
    Trait = pub$Trait,
    Published_H2 = pub$Published_H2,
    H2_uncorrected = round(h2_uncorrected, 3),
    CI_lower_uncorrected = round(CI_uncorrected[1], 3),
    CI_upper_uncorrected = round(CI_uncorrected[2], 3),
    H2_corrected = round(h2_corrected, 3),
    CI_lower_corrected = round(CI_corrected[1], 3),
    CI_upper_corrected = round(CI_corrected[2], 3),
    VF_absolute = round(VF, 3),
    VF_VP_ratio = round(VF / VP_uncorrected, 3)
  ))

}

##TASK3: RESULTS SUMMARY ----
rownames(results_Jury) <- NULL
print(results_Jury)

