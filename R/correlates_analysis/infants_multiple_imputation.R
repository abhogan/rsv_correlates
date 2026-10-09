source("R/functions.R")

set.seed(12)

# read in data to which model being fitted
dat_raw <- readRDS("data/infants_RR_data_for_model_fit.rds")

dat_RR <- escalc(measure="RR",
                 ai=Intervention_num_events,
                 bi=Intervention_num_at_risk-Intervention_num_events,
                 ci=Reference_num_events,
                 di=Reference_num_at_risk-Reference_num_events,
                 data=dat_raw) %>%
  mutate(Classification = factor(Classification, levels = c("SYMPTOMATIC", "MODERATE", "SEVERE"))) %>%
  mutate(Ab_var = ((log10(Ab_upper) - log10(Ab_lower))/(2*1.96))^2) %>%
  mutate(log10Ab = log10(rel_value))

d <- dat_RR

# set key params
n_imputations <- 50
len_params <- 4
alpha_CI <- 0.95

# set up place to store imputations
param_best_imputed <- matrix(NA, n_imputations, len_params)
imputed_datasets <- vector(n_imputations, mode = "list")
var_best_imputed <- vector(n_imputations, mode = "list")

# do the multiple imputation
for (j in 1:n_imputations){
  # make imputed data
  data_imputed <- d

  # need to sample from each Ab
  data_imputed$log10Ab <- t(rmvnorm(n=1, mean = d$log10Ab, sigma = diag(d$Ab_var)))
  imputed_datasets[[j]] <- data_imputed

  # analyse imputed datasets as before
    imputed_model <- rma.mv(yi,
                            vi,
                            mods = ~ 1 + log10Ab:Classification,
                            method = 'REML',
                            random = ~ (1|Drug_dose),
                            data = data_imputed)

  param_best_imputed[j,] <- imputed_model$beta
  var_best_imputed[[j]] <- imputed_model$vb
}

mod_original <- readRDS("models/infants_mod2_varyslope_REML.rds")

# combine outputs using Rubin's Rules
param_imputed_est <- colMeans(param_best_imputed)

var_within <-Reduce('+',var_best_imputed)/n_imputations
var_between <- fun.var.between(param_best_imputed)
var_total <- var_within + (1+1/n_imputations) * var_between

var_within/var_between
var_within/var_total

param_imputed_est_ci <- cbind(param_imputed_est-qnorm((1+alpha_CI)/2)*sqrt(diag(var_total)),param_imputed_est+qnorm((1+alpha_CI)/2)*sqrt(diag(var_total)))
param_imputed_est_ci

###################################################
# produce table of point estimates and CIs for model fitted with and without multiple imputation (i.e. with and without the x-axis uncertainty incorporated)
mod_original$beta
mod_original$ci.ub
mod_original$ci.lb

param_imputed_est
param_imputed_est_ci

# table of estimated params on log scale
table_params <- data.frame(
  Parameter = rownames(param_imputed_est_ci),
  Original_mod_est = round(mod_original$beta,2),
  Original_mod_lower = round(mod_original$ci.lb,2),
  Original_mod_upper = round(mod_original$ci.ub,2),
  MI_mod_est = round(param_imputed_est,2),
  MI_mod_lower = round(param_imputed_est_ci[,1],2),
  MI_mod_upper = round(param_imputed_est_ci[,2],2)
) %>%
  mutate(Original = paste0(Original_mod_est, " (", Original_mod_lower, ", ", Original_mod_upper, ")"),
         MultipleImputation = paste0(MI_mod_est, " (", MI_mod_lower, ", ", MI_mod_upper, ")"))

write_csv(table_params, "results/multiple_imputation/comparison_table_infants.csv")
