rm(list = ls())

##PACKAGES ----
library(lme4)
library(MCMCglmm)

##TASK1: DATA IMPORT AND CLEANING ----
source("R/Kenkel_SE_function.R")

qpcr <- read.csv("Data/Kenkel/Recruit_ResponseToHeatStress_Singlets.csv")
qpcr$parent <- as.factor(qpcr$parent)
qpcr <- subset(qpcr, individ == "sol") # single recruits only
qpcr$AprAreaNorm <- as.numeric(as.character(qpcr$AprAreaNorm))

# Stacking and normalizing data for growth models
qpcr$recr <- c(1:length(qpcr[,1]))
dat <- qpcr[,c(1:5,8,10,12,13,15,21,30)]
dlog <- dat[,c(1:5,12)]
dlog$gr1 <- (log((dat$MayAreaNorm/dat$AprAreaNorm),2))/5   # growth rate per week in rearing
dlog$gr2 <- (log((dat$JunAreaNorm/dat$MayAreaNorm),2))/2.5 # growth rate per week in expt
gro <- stack(dlog[,7:8])
gro <- cbind(gro, dlog[,1:6])
names(gro)[1:2] <- c("growth","time")

##TASK2: MODEL FITTING ----
# Priors
prior1 <- list(R = list(V = 1, nu = 0.002),
               G = list(G1 = list(V = 1, nu = 0.002),
                        G2 = list(V = 1, nu = 0.002)))

prior2 <- list(R = list(V = 1, nu = 0.002),
               G = list(G1 = list(V = 1, nu = 0.002),
                        G2 = list(V = 1, nu = 0.002),
                        G3 = list(V = 1, nu = 0.002)))

# Model 1 - Rearing growth (Bairos-Novak H2 = 0.27)
gro1 <- subset(gro, time == "gr1")
m1 <- MCMCglmm(growth ~ origin, random = ~tile + parent,
               data = gro1, prior = prior1,
               nitt = 50000, thin = 20, burnin = 10000,
               verbose = FALSE)
summary(m1)

# Model 2 - Heat experiment growth (Bairos-Novak H2 = 0.15)
# Note: VG includes parent + treatment:parent (GxE variance)
gro2 <- subset(gro, time == "gr2")
m2 <- MCMCglmm(growth ~ origin*treatment,
               random = ~tile + parent + treatment:parent,
               data = gro2, prior = prior2,
               nitt = 50000, thin = 20, burnin = 10000,
               verbose = FALSE)
summary(m2)

##TASK3: HERITABILITY CALCULATIONS ----
# VG = parent variance (broad-sense)
# VP_uncorrected = sum of all random effect variances (what Kenkel/Bairos-Novak reported)
# VP_corrected = VP_uncorrected + VF (de Villemereuil 2018 correction)
# VF = variance explained by fixed effects = var(as.vector(predict(model)))

# Model 1 - Rearing growth
VG_m1 <- mean(m1$VCV[, 'parent'])
VP_uncorrected_m1 <- mean(rowSums(m1$VCV))
VF_m1 <- var(as.vector(predict(m1)))
VP_corrected_m1 <- VP_uncorrected_m1 + VF_m1
h2_uncorrected_m1 <- VG_m1 / VP_uncorrected_m1
h2_corrected_m1 <- VG_m1 / VP_corrected_m1

# Model 2 - Heat experiment growth
VG_m2 <- mean(m2$VCV[, 'parent'] + m2$VCV[, 'treatment:parent'])
VP_uncorrected_m2 <- mean(rowSums(m2$VCV))
VF_m2 <- var(as.vector(predict(m2)))
VP_corrected_m2 <- VP_uncorrected_m2 + VF_m2
h2_uncorrected_m2 <- VG_m2 / VP_uncorrected_m2
h2_corrected_m2 <- VG_m2 / VP_corrected_m2

##TASK4: 95% CREDIBLE INTERVALS ----
# CIs come free from MCMCglmm posterior - no bootstrapping needed

# Model 1
CI_uncorrected_m1 <- HPDinterval(m1$VCV[,'parent'] / rowSums(m1$VCV))
CI_corrected_m1 <- HPDinterval(m1$VCV[,'parent'] / (rowSums(m1$VCV) + VF_m1))

# Model 2
CI_uncorrected_m2 <- HPDinterval((m2$VCV[,'parent'] + m2$VCV[,'treatment:parent']) / rowSums(m2$VCV))
CI_corrected_m2 <- HPDinterval((m2$VCV[,'parent'] + m2$VCV[,'treatment:parent']) / (rowSums(m2$VCV) + VF_m2))

##TASK5: RESULTS SUMMARY ----
results_Kenkel <- data.frame(
  Trait = c("Rearing growth", "Heat experiment growth"),
  Published_H2 = c(0.27, 0.15),
  H2_uncorrected = c(h2_uncorrected_m1, h2_uncorrected_m2),
  CI_lower_uncorrected = c(CI_uncorrected_m1[1], CI_uncorrected_m2[1]),
  CI_upper_uncorrected = c(CI_uncorrected_m1[2], CI_uncorrected_m2[2]),
  H2_corrected = c(h2_corrected_m1, h2_corrected_m2),
  CI_lower_corrected = c(CI_corrected_m1[1], CI_corrected_m2[1]),
  CI_upper_corrected = c(CI_corrected_m1[2], CI_corrected_m2[2]),
  VF_absolute = c(round(VF_m1, 3), round(VF_m2, 3)),
  VF_VP_ratio = c(round(VF_m1/VP_uncorrected_m1, 3), 
                  round(VF_m2/VP_uncorrected_m2, 3))
)

rownames(results_Kenkel) <- NULL
print(results_Kenkel)

