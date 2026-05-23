rm(list = ls())

##PACKAGES ----
library(MCMCglmm)
library(tidyverse)

##TASK1: DATA IMPORT ----
dat <- read.csv("Data/Muller/Phenotype_metrics_measured.csv")
dat$Genotype.. <- as.factor(dat$Genotype..)
dat$Treatment <- as.factor(dat$Treatment)

##TASK2: MODEL FITTING ----
# Model: trait ~ Treatment + (1|Genotype..)
# Treatment is fixed effect (captures Temp + pH combined)
# Genotype is random effect — VG = among-genotype variance (broad-sense H²)
# No published H² to compare against — comparing uncorrected vs corrected only

prior <- list(R = list(V = 1, nu = 0.002),
              G = list(G1 = list(V = 1, nu = 0.002)))

fit_model <- function(trait){
  df <- dat[!is.na(dat[[trait]]), ]
  MCMCglmm(as.formula(paste(trait, "~ Treatment")),
           random = ~Genotype..,
           family = "gaussian",
           prior = prior,
           data = df,
           nitt = 1060000, burnin = 105000, thin = 100,
           verbose = FALSE)
}

m_growth <- fit_model("Corrected.BW..g.cm2.day.")
m_yield <- fit_model("Change.Yield")
dat$log_Symbionts <- log(dat$Symbionts.cm2 + 1)
m_zoox <- fit_model("log_Symbionts")
m_pr <- fit_model("P.R")
m_chl <- fit_model("Total.Chl.cell")

##TASK3: HERITABILITY CALCULATIONS ----
calc_H2_muller <- function(model, data, trait){
  VG <- mean(model$VCV[, 'Genotype..'])
  VP_uncorrected <- mean(rowSums(model$VCV))
  VF <- var(as.vector(predict(model)))
  VP_corrected <- VP_uncorrected + VF
  h2_unc <- VG / VP_uncorrected
  h2_cor <- VG / VP_corrected
  CI_unc <- HPDinterval(model$VCV[,'Genotype..'] / rowSums(model$VCV))
  CI_cor <- HPDinterval(model$VCV[,'Genotype..'] / (rowSums(model$VCV) + VF))
  data.frame(
    Trait = trait,
    Published_H2 = NA,
    H2_uncorrected = round(h2_unc, 2),
    CI_lower_uncorrected = round(CI_unc[1], 2),
    CI_upper_uncorrected = round(CI_unc[2], 2),
    H2_corrected = round(h2_cor, 2),
    CI_lower_corrected = round(CI_cor[1], 2),
    CI_upper_corrected = round(CI_cor[2], 2),
    VF_absolute = round(VF, 3),
    VF_VP_ratio = round(VF / VP_uncorrected, 3)
  )
}

##TASK4: RESULTS SUMMARY ----
results_Muller <- rbind(
  calc_H2_muller(m_growth, dat, "Growth (buoyant weight)"),
  calc_H2_muller(m_yield, dat, "Photosynthetic yield"),
  calc_H2_muller(m_zoox, dat, "Zooxanthellae density"),
  calc_H2_muller(m_pr, dat, "P:R ratio"),
  calc_H2_muller(m_chl, dat, "Chlorophyll concentration")
)

rownames(results_Muller) <- NULL
print(results_Muller)

