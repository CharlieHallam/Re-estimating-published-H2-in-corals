rm(list = ls())

##PACKAGES ----
library("lme4")
library("tidyverse")


##TASK1: DATA IMPORT & CLEANING ----
HeatTol <- read.csv("Data/dixon15_larvalHeatSurvival.csv")

HeatTol <- HeatTol |>
  mutate(rep = paste(family, rep, sep = "_"),
         well = paste(rep, well, sep = "_"),
         OLRE = 1:nrow(HeatTol),
         time = as.factor(time)) |>
  filter(well != "AB_3_2")

HeatTol$timeCont <- as.numeric(HeatTol$time)

##TASK2: MODEL FITTING ----
# Model glm1 - full model with OLRE for overdispersion testing
glm1 <- glmer(cbind(count, 20 - count) ~ time + (1|sire) + (1|dam) + (1|sire:dam) + 
                (1|rep) + (1|well) + (1|OLRE), family = binomial,
              data = filter(HeatTol, time %in% c(27, 31, 37)))
summary(glm1)

# Model glm1.2 - OLRE removed for variance component extraction
# Note: OLRE absorbs overdispersion only - not a biological variance component
glm1.2 <- update(glm1, .~. -(1|OLRE))
REvar <- as.data.frame(VarCorr(glm1.2))
REvar$H2 <- REvar[, 4]/(sum(REvar[, 4]) + 1) # +1 for Vr on latent logit scale
REvar

##TASK3: HERITABILITY CALCULATIONS ----
# Broad-sense H² = VG/VP where VG = Vsire + Vdam + Vsire:dam
# VP_uncorrected = sum of random effect variances (what Bairos-Novak reported)
# VP_corrected = VP_uncorrected + VF (de Villemereuil 2018 correction)
# VF = variance explained by time fixed effect = var(predict(model, re.form=NA))

VG <- REvar[REvar$grp == "sire", "vcov"] +
  REvar[REvar$grp == "dam", "vcov"] +
  REvar[REvar$grp == "sire:dam", "vcov"]

VP_uncorrected <- sum(REvar$vcov)
h2_uncorrected <- VG / VP_uncorrected

VF <- var(predict(glm1.2, re.form = NA))
VP_corrected <- sum(REvar$vcov) + VF
h2_corrected <- VG / VP_corrected

##TASK4: 95% CIs ----
# Bootstrap CIs - glmer does not support REML-MVN (merDeriv incompatible
# with multiple random effects), so bootstrap resampling used instead
HeatTol_filtered <- filter(HeatTol, time %in% c(27, 31, 37))

# Uncorrected H2 95% CIs
boot_H2_uncorrected <- replicate(1000, {
  boot_data <- HeatTol_filtered[sample(nrow(HeatTol_filtered), replace = TRUE), ]
  tryCatch({
    suppressWarnings({
      boot_model <- update(glm1.2, data = boot_data)
      REvar <- as.data.frame(VarCorr(boot_model))
      VG <- sum(REvar[REvar$grp %in% c("sire", "dam", "sire:dam"), "vcov"])
      VP <- sum(REvar$vcov)
      VG / VP
    })
  }, error = function(e) NA)
})

# Corrected H2 95% CIs
boot_H2_corrected <- replicate(1000, {
  boot_data <- HeatTol_filtered[sample(nrow(HeatTol_filtered), replace = TRUE), ]
  tryCatch({
    suppressWarnings({
      boot_model <- update(glm1.2, data = boot_data)
      REvar <- as.data.frame(VarCorr(boot_model))
      VG <- sum(REvar[REvar$grp %in% c("sire", "dam", "sire:dam"), "vcov"])
      VF <- var(predict(boot_model, re.form = NA))
      VP <- sum(REvar$vcov) + VF
      VG / VP
    })
  }, error = function(e) NA)
})

CI_lower_uncorrected <- quantile(boot_H2_uncorrected, 0.025, na.rm = TRUE)
CI_upper_uncorrected <- quantile(boot_H2_uncorrected, 0.975, na.rm = TRUE)
CI_lower_corrected <- quantile(boot_H2_corrected, 0.025, na.rm = TRUE)
CI_upper_corrected <- quantile(boot_H2_corrected, 0.975, na.rm = TRUE)

##TASK5: RESULTS SUMMARY ----
results_Dixon <- data.frame(
  Species = "Acropora millepora",
  Published_H2 = 0.87,
  H2_uncorrected = round(h2_uncorrected, 2),
  CI_lower_uncorrected = round(CI_lower_uncorrected, 2),
  CI_upper_uncorrected = round(CI_upper_uncorrected, 2),
  H2_corrected = round(h2_corrected, 2),
  CI_lower_corrected = round(CI_lower_corrected, 2),
  CI_upper_corrected = round(CI_upper_corrected, 2),
  VF_absolute = round(VF, 3),
  VF_VP_ratio = round(VF / VP_uncorrected, 3)
)

rownames(results_Dixon) <- NULL
print(results_Dixon)
