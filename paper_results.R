# Run through all code in "driver_publish.R" first - before stepping through this code

# ABSTRACT
mod2_infants <- readRDS("models/infants_mod2_varyslope_REML.rds")
round((1-exp(mod2_infants$beta))*100)[2:4]
round((1-exp(mod2_infants$ci.ub))*100)[2:4]
round((1-exp(mod2_infants$ci.lb))*100)[2:4]

mod2_adults <- readRDS("models/adults_mod2_varyslope_REML.rds")
round((1-exp(mod2_adults$beta))*100)[2:4]
round((1-exp(mod2_adults$ci.ub))*100)[2:4]
round((1-exp(mod2_adults$ci.lb))*100)[2:4]

# Model 1: Single intercept and slope
mod1_infants <- readRDS("models/infants_mod1_singleslope_singleint_REML.rds")
mod1_adults <- readRDS("models/adults_mod1_singleslope_singleint_REML.rds")

# check difference between neuts and IgG
source("R/test_difference_neuts_IgG/test_difference_neuts_IgG.R")

# Read in the RR dataframe for infants model with single int and slope, and fit model
dat_RR_infants <- readRDS("models/infants_metafor_mod_datRR.rds")

# Read in RR dataframe for adults model with single int and slope, and fit model
dat_RR_adults <- readRDS("models/adults_metafor_mod_datRR.rds")

cor.test(dat_RR_infants[which(dat_RR_infants$Classification=="SYMPTOMATIC"),]$rel_value,
         dat_RR_infants[which(dat_RR_infants$Classification=="SYMPTOMATIC"),]$Efficacy,
         method = "spearman")
cor.test(dat_RR_infants[which(dat_RR_infants$Classification=="MODERATE"),]$rel_value,
         dat_RR_infants[which(dat_RR_infants$Classification=="MODERATE"),]$Efficacy,
         method = "spearman")
cor.test(dat_RR_infants[which(dat_RR_infants$Classification=="SEVERE"),]$rel_value,
         dat_RR_infants[which(dat_RR_infants$Classification=="SEVERE"),]$Efficacy,
         method = "spearman")

cor.test(dat_RR_adults[which(dat_RR_adults$Classification=="1 symptom"),]$rel_value,
         dat_RR_adults[which(dat_RR_adults$Classification=="1 symptom"),]$Efficacy,
         method = "spearman")
cor.test(dat_RR_adults[which(dat_RR_adults$Classification=="2 symptoms"),]$rel_value,
         dat_RR_adults[which(dat_RR_adults$Classification=="2 symptoms"),]$Efficacy,
         method = "spearman")
cor.test(dat_RR_adults[which(dat_RR_adults$Classification=="3 symptoms"),]$rel_value,
         dat_RR_adults[which(dat_RR_adults$Classification=="3 symptoms"),]$Efficacy,
         method = "spearman")

## We initially allowed...
mod1_infants
mod1_adults

## Next, given the observed...
mod2_REML <- rma.mv(yi,
                    vi,
                    mods = ~  log10Ab + log10Ab:Classification,
                    method = 'REML',
                    random = ~ (1|Drug),
                    data = dat_RR_infants)

anova(mod2_REML, btt = c(3,4))

round((1-exp(mod2_infants$beta))*100)[2:4]
round((1-exp(mod2_infants$ci.ub))*100)[2:4]
round((1-exp(mod2_infants$ci.lb))*100)[2:4]

## In older adults, there was a similar trend...
mod2_REML <- rma.mv(yi,
                    vi,
                    mods = ~ log10Ab + log10Ab:Classification,
                    method = 'REML',
                    random = ~ (1|Drug),
                    data = dat_RR_adults)

anova(mod2_REML, btt = c(3,4))

round((1-exp(mod2_adults$beta))*100)[2:4]
round((1-exp(mod2_adults$ci.ub))*100)[2:4]
round((1-exp(mod2_adults$ci.lb))*100)[2:4]

# Comparison with existing, para 3
# This aligns with estimates from our model, which predicats a ...
round((1-exp(mod2_infants$beta))*100)[2]
round((1-exp(mod2_infants$ci.ub))*100)[2]
round((1-exp(mod2_infants$ci.lb))*100)[2]
# These estimates are once again in line with our estimate of a ...
round((1-exp(mod2_infants$beta))*100)[4]
round((1-exp(mod2_infants$ci.ub))*100)[4]
round((1-exp(mod2_infants$ci.lb))*100)[4]

# In the correlates of protection study of older adults, ...
round((1-exp(mod2_adults$beta))*100)[2:4]

# Infant protection numbers

# Get modelled protection at fold-rise for Nirsevimab
preds3 <- predict(mod2_infants, newmods = cbind(0,0,log10(217.1)))
sev3 <- paste0(conv_sev(preds3$pred), " (", conv_sev(preds3$ci.ub), ", ", conv_sev(preds3$ci.lb), ")")
sev3

# calculate fold-change in relative risk reduction for different antibody fold-rises
intercept <- mod2_adults$beta[1,1]
slope <- mod2_adults$beta[2:4,1]
RR_0_lower <- exp(intercept + slope * log10(6))
RR_0_upper <- exp(intercept + slope * log10(12))
RR_12_lower <- exp(intercept + slope * log10(6*1.2))
RR_12_upper <- exp(intercept + slope * log10(12*1.2))
RR_15_lower <- exp(intercept + slope * log10(6*1.5))
RR_15_upper <- exp(intercept + slope * log10(12*1.5))

RR_foldchange_lower12 <- RR_0_lower / RR_12_lower
RR_foldchange_upper12 <-  RR_0_upper / RR_12_upper

RR_foldchange_lower15 <- RR_0_lower / RR_15_lower
RR_foldchange_upper15 <- RR_0_upper / RR_15_upper

min(c(RR_foldchange_lower12, RR_foldchange_upper12, RR_foldchange_lower15, RR_foldchange_upper15))
max(c(RR_foldchange_lower12, RR_foldchange_upper12, RR_foldchange_lower15, RR_foldchange_upper15))

# calculate adult protection at different fold-rises
foldrise <- 12*1.5
foldrise_log10 <- log10(foldrise)
preds1 <- predict(mod2_adults, newmods = cbind(foldrise_log10,0,0))
preds2 <- predict(mod2_adults, newmods = cbind(0,foldrise_log10,0))
preds3 <- predict(mod2_adults, newmods = cbind(0,0,foldrise_log10))

sev1 <- paste0(conv_sev(preds1$pred), " (", conv_sev(preds1$ci.ub), ", ", conv_sev(preds1$ci.lb), ")")
sev2 <- paste0(conv_sev(preds2$pred), " (", conv_sev(preds2$ci.ub), ", ", conv_sev(preds2$ci.lb), ")")
sev3 <- paste0(conv_sev(preds3$pred), " (", conv_sev(preds3$ci.ub), ", ", conv_sev(preds3$ci.lb), ")")
sev1
sev2
sev3


# TABLE S9
mod2_infants <- readRDS("models/infants_mod2_varyslope_REML.rds")
round((1-exp(mod2_infants$beta))*100,1)[2:4]
round((1-exp(mod2_infants$ci.ub))*100,1)[2:4]
round((1-exp(mod2_infants$ci.lb))*100,1)[2:4]

mod2_adults <- readRDS("models/adults_mod2_varyslope_REML.rds")
round((1-exp(mod2_adults$beta))*100,1)[2:4]
round((1-exp(mod2_adults$ci.ub))*100,1)[2:4]
round((1-exp(mod2_adults$ci.lb))*100,1)[2:4]

