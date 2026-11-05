
# all adult immunogenicity studies
adult_studies <- study_numbers %>%
  # replace VAX with R in Study_number %>%
  mutate(Study_number = str_replace(Study_number, "VAX", "R")) %>%
  filter(Type == "immunogenicity",
         Adult_study == "Y",
         Measured_in == "older adults") %>%
  select(Study_number)

# adult immunogenicity studies that link to efficacy
linked_studies <- study_numbers %>%
  filter(Link_to_efficacy == "Y",
         Adult_study == "Y") %>%
  select(Study_number)%>%
  # replace VAX with R in Study_number %>%
  mutate(Study_number = str_replace(Study_number, "VAX", "R"))

# read in raw antibody data and clean up; filter to relevant studies and data points, and rename products where relevant
dat <- dat_ab_raw %>%
  mutate(Study_number = str_replace(Study_number, "VAX", "R")) %>%
  filter(Study_number %in% adult_studies$Study_number) %>%
  select(
    Study_number,
    First_author,
    Pharma,
    Drug,
    Drug_tested,
    Dose_simple,
    Drug_group,
    Drug_group_2,
    Drug_group_3,
    Subjects,
    Age_class,
    Scale,
    Assay_variant,
    Ab_type_group,
    Ab_type_group_2,
    Time_d,
    Time_rel_to,
    Treatment_group,
    Dose_group,
    Value,
    Placebo_value,
    Placebo_value_t0,
    Strain_group,
    Row_id,
    Time0_row_id,
    Placebo_row_id,
    Value_lower,
    Value_upper,
    Notes,
    Data_checked) %>%
  rename(Study_number_ab = Study_number) %>%
  filter(Time_d <= 365) %>%
  filter(Age_class %in% c("older adults")) %>%
  filter(Ab_type_group != "IgA") %>%
  # for R40, only require dose group that was not combined with SIIV
  filter((Study_number_ab == "R40" & Dose_group %in% c(0,6)) | Study_number_ab != "R40") %>%
  # only want adjuvanted dose for R52
  filter((Study_number_ab == "R52" & Dose_group %in% c(0,2) ) | Study_number_ab != "R52") %>%
  # for R67, only want Ad26.RSV.preF-RSV preF protein formulation in which efficacy measured
  filter((Study_number_ab == "R67" & Drug_tested %in% c("placebo", "Ad26.RSV.preF-RSV preF protein")) | Study_number_ab != "R67") %>%
  mutate(Drug = if_else(Drug == "Ad26.RSV.preF and Ad26.RSV.preF-RSV preF protein", "Ad26.RSV.preF-RSV preF protein", Drug)) %>%
  # keep times 0, 30 for R48
  filter((Study_number_ab == "R48" & Time_d %in% c(0,30)) | Study_number_ab != "R48") %>%
  # for R94, only want combined A/B assay rather than A and B separately (both were reported)
  filter((Study_number_ab == "R94" & Assay_variant == "combined A/B") | Study_number_ab != "R94") %>%
  # for R89, exclude some duplicate data rows, and note which entries are cases vs non-cases
  #filter(!Row_id %in% c(1911:1926)) %>%
  #mutate(Ab_type_group_2 = if_else(Study_number_ab == "R89", paste0(Ab_type_group_2, ", ", Notes), Ab_type_group_2)) %>%
  #mutate(Case = Notes) %>%
  # for R180, filter out as rise data duplicated in another study
  filter(!Study_number_ab == "R180") %>%
  # rename products
  mutate(Drug = if_else(Drug == "RSVPreF3", "Arexvy", Drug)) %>%
  mutate(Drug = if_else(Drug == "RSVpreF", "Abrysvo", Drug))%>%
  mutate(Drug = if_else(Drug == "mRNA-1345", "mRESVIA", Drug)) %>%
  mutate(Group = paste0(Study_number_ab, Age_class, Treatment_group, Dose_group, Ab_type_group)) %>%
  mutate(Group = if_else(is.na(Ab_type_group_2),
                         Group,
                         paste0(Group, Ab_type_group_2))) %>%
  mutate(Time_d = as.numeric(Time_d),
         Subjects = as.numeric(Subjects),
         Placebo_value_t0 = as.numeric(Placebo_value_t0),
         Placebo_value = as.numeric(Placebo_value),
         Dose_simple = as.character(Dose_simple))

dat <- transform_to_log10(dat)

# calculate relative to placebo at t0
dat$rel_placebo_t0_log10 <- dat$value_log10 - dat$placebo_value_t0_log10

dat_older <- dat %>%
  mutate(Treatment_group_label = factor(Treatment_group, levels = c("drug", "placebo"), labels = c("immunised", "placebo")))

#write_csv(select(dat_older, Row_id), "general_older.csv")

###################################################################
# fold rise relative to time 0
dat_sub_0 <- filter(dat_older, Time_d %in% c(0,1), Treatment_group == "drug") %>%
  select(Row_id, value_log10, Value_lower, Value_upper, Study_number_ab) %>%
  rename(value_t0_log10 = value_log10,
         Value_lower_t0 = (Value_lower),
         Value_upper_t0 = (Value_upper),
         Time0_row_id = Row_id) %>%
  mutate(Time0_row_id = suppressWarnings(as.numeric(Time0_row_id)))

# fold rise relative to placebo
dat_sub_placebo <- filter(dat_older, Treatment_group == "placebo") %>%
  select(Row_id, value_log10, Value_lower, Value_upper, Study_number_ab) %>%
  rename(value_placebo_log10 = value_log10,
         Value_lower_placebo = (Value_lower),
         Value_upper_placebo = (Value_upper),
         Placebo_row_id = Row_id) %>%
  mutate(Placebo_row_id = suppressWarnings(as.numeric(Placebo_row_id)))

###################################################################
# combine data on fold rise relative to placebo and time0
dat_foldrise <- dat_older %>%
  filter(Time_d != 0, Time_d != 1, Treatment_group != "placebo") %>%
  mutate(Time0_row_id = as.numeric(Time0_row_id),
         Placebo_row_id = suppressWarnings(as.numeric(Placebo_row_id)),
         Dose_simple = as.numeric(Dose_simple)) %>%
  select(Row_id,
         Study_number_ab,
         First_author,
         Pharma,
         Drug,
         Drug_group_2,
         Drug_tested,
         Group,
         Dose_simple,
         Subjects,
         Age_class,
         Ab_type_group,
         Ab_type_group_2,
         Time_d,
         Dose_group,
         Placebo_value,
         Row_id,
         Time0_row_id,
         Placebo_row_id,
         Value_lower,
         Value_upper,
         value_log10,
         placebo_value_log10) %>%
  left_join(dat_sub_0) %>%
  left_join(dat_sub_placebo) %>%
  # calculate fold rise either relative to placebo, or relative to time 0 if no placebo value
  mutate(fold_rise_rel_placebo_log10 = if_else(!is.na(placebo_value_log10), value_log10 - placebo_value_log10, value_log10 - value_t0_log10),
         Value_lower = as.numeric(Value_lower),
         Value_upper = as.numeric(Value_upper)) %>%
  # retain maximum value
  group_by(Study_number_ab, Group, Dose_simple) %>%
  #filter(fold_rise_rel_placebo_log10 == max(fold_rise_rel_placebo_log10, na.rm = T)) %>%
  filter(Time_d>=6) %>%
  filter(Time_d == min(Time_d)) %>%
  ungroup() %>%
  # rename
  mutate(rel_value = fold_rise_rel_placebo_log10) %>%
  # if placebo exists, use upper and lower bounds of placebo, else use upper and lower bounds of value at t0
  mutate(Value_lower_placebo_temp = if_else(!is.na(placebo_value_log10), Value_lower_placebo, Value_lower_t0),
         Value_upper_placebo_temp = if_else(!is.na(placebo_value_log10), Value_upper_placebo, Value_upper_t0),
         Value_placebo_temp = if_else(!is.na(placebo_value_log10), placebo_value_log10, value_t0_log10))%>%
  select(Row_id, Study_number_ab, First_author, Pharma, Drug, Drug_group_2, Drug_tested, Dose_simple, Ab_type_group, Ab_type_group_2, Subjects, Time_d, value_log10, value_t0_log10, rel_value, Value_placebo_temp, Value_lower_placebo_temp, Value_upper_placebo_temp, Value_lower, Value_upper, Dose_group) %>%
  # convert to log scale
  # mutate(Value_lower_placebo_temp = log10(as.numeric(Value_lower_placebo_temp)),
  #        Value_upper_placebo_temp = log10(as.numeric(Value_upper_placebo_temp)),
  #        Value_lower = log10(Value_lower),
  #        Value_upper = log10(Value_upper)) %>%
  # calculate upper and lower bounds on fold rise of Ab titre
  mutate(placebo_sd = (Value_upper_placebo_temp - Value_placebo_temp)/1.96,
         Value_sd = (Value_upper - value_log10)/1.96,
         placebo_var = placebo_sd^2,
         Value_var = Value_sd^2,
         Total_var = (placebo_var + Value_var),
         Total_sd = sqrt(Total_var),
         Mean = rel_value,
         lower = Mean-1.96*Total_sd,
         upper = Mean+1.96*Total_sd,
         var = Total_var) %>%
  mutate(Total_sd = if_else(Study_number_ab == "R123", Value_sd, Total_sd),
         lower = if_else(Study_number_ab == "R123", Mean-1.96*Total_sd, lower),
         upper = if_else(Study_number_ab == "R123", Mean+1.96*Total_sd, upper),
         var = if_else(Study_number_ab == "R123", Value_var, var)) %>%
  select(-c(placebo_sd, Value_sd, placebo_var, Value_var, Total_var, Total_sd, Mean, Value_placebo_temp, Value_lower_placebo_temp, Value_upper_placebo_temp))

# save the data to use in the forest plots
saveRDS(dat_foldrise, "R/generate_rise_data/temp/olderadult_antibody_rise.rds")

###################################################################

# summarise over A and B
dat_foldrise_summarised <- dat_foldrise %>%
  select(Study_number_ab, First_author, Pharma, Drug, Ab_type_group, Dose_simple, Subjects, lower, upper, rel_value, var) %>%
  group_by(Study_number_ab, First_author, Pharma, Drug, Dose_simple, Ab_type_group) %>%
  mutate(weights = Subjects/sum(Subjects)) %>%
  summarise(rel_value = weighted.mean(rel_value, Subjects),
            var = sum(weights^2*var), # using var(w_1X + w_2Y) = w_1^2Var(X) + w_2^2Var(Y)
            sd = sqrt(var),
            Subjects = mean(Subjects)) %>%
  ungroup() %>%
  mutate(Ab_lower = rel_value-1.96*sd,
         Ab_upper = rel_value+1.96*sd)%>%
  arrange(desc(Ab_type_group), Drug, First_author)

# save the data to generate the pooled values for the forest plots
saveRDS(dat_foldrise_summarised, "R/generate_rise_data/temp/olderadult_antibody_rise_summarised.rds")

ggplot(data = dat_foldrise_summarised, aes(x = 10^rel_value, y = Drug, colour = Ab_type_group)) +
  geom_point() +
  geom_errorbarh(aes(xmin = 10^Ab_lower, xmax = 10^Ab_upper), height = 0.2) +
  scale_x_continuous(trans = "log10") +
  theme_bw() +
  facet_wrap(~Ab_type_group, scales = "free_y")
#####################################################################

# filter to neuts for forest plot pooled values
dat_foldrise_correlates <- dat_foldrise_summarised %>%
  filter(Ab_type_group == "neutralising")

# include pooled values if dataset filtered to each drug
pooled_results <- NULL
isquared <- NULL
sigma2 <- NULL
drug_name <- unique(dat_foldrise_correlates$Drug)

for (i in c(1:4,6)){
  dr <- drug_name[i]
  mod_out <- rma.mv(rel_value,
                    var,
                    mods = ~  1,
                    random = ~ 1 | Study_number_ab,
                    method = 'REML',
                    data = filter(dat_foldrise_correlates, Drug == dr))

  temp <- data.frame(Drug = dr,
                     rel_value = 10^mod_out$beta[,1],
                     Ab_upper = 10^mod_out$ci.ub,
                     Ab_lower = 10^mod_out$ci.lb)
  pooled_results <- rbind(pooled_results, temp)
  temp2 <- data.frame(Drug = dr,
                      isquared =  calc.i2(mod_out))
  isquared <- rbind(isquared, temp2)
  sigma2 <- rbind(sigma2, data.frame(Drug = dr,
                                     sigma2 = round(mod_out$sigma2, 3)))
}

for (i in c(5)){
  dr <- drug_name[i]
  temp <- filter(dat_foldrise_correlates, Drug == dr) %>%
    select(Drug, rel_value, Ab_upper, Ab_lower) %>%
    mutate(rel_value = 10^rel_value,
           Ab_upper = 10^Ab_upper,
           Ab_lower = 10^Ab_lower)

  pooled_results <- rbind(pooled_results, temp)
}


pooled_results_out <- pooled_results %>%
  left_join(isquared) %>%
  left_join(sigma2)

rownames(pooled_results_out) <- NULL

saveRDS(pooled_results_out, "data/olderadult_antibody_rise_pooled_neuts.rds")

###################################################################
# not all studies included in the correlates analysis, so need to generate pooled values for correlates analysis

# filter to neuts for forest plot pooled values
dat_foldrise_correlates <- dat_foldrise_summarised %>%
  filter(Ab_type_group == "neutralising",
         Study_number_ab %in% linked_studies$Study_number)

# include pooled values if dataset filtered to each drug
pooled_results <- NULL
isquared <- NULL
sigma2 <- NULL
drug_name <- unique(dat_foldrise_correlates$Drug)

for (i in c(1:4,6)){
  dr <- drug_name[i]
  mod_out <- rma.mv(rel_value,
                    var,
                    mods = ~  1,
                    random = ~ 1 | Study_number_ab,
                    method = 'REML',
                    data = filter(dat_foldrise_correlates, Drug == dr))

  temp <- data.frame(Drug = dr,
                     rel_value = 10^mod_out$beta[,1],
                     Ab_upper = 10^mod_out$ci.ub,
                     Ab_lower = 10^mod_out$ci.lb)
  pooled_results <- rbind(pooled_results, temp)
  temp2 <- data.frame(Drug = dr,
                      isquared =  calc.i2(mod_out))
  isquared <- rbind(isquared, temp2)
  sigma2 <- rbind(sigma2, data.frame(Drug = dr,
                                     sigma2 = round(mod_out$sigma2, 3)))
}

for (i in c(5)){
  dr <- drug_name[i]
  temp <- filter(dat_foldrise_correlates, Drug == dr) %>%
    select(Drug, rel_value, Ab_upper, Ab_lower) %>%
    mutate(rel_value = 10^rel_value,
           Ab_upper = 10^Ab_upper,
           Ab_lower = 10^Ab_lower)

  pooled_results <- rbind(pooled_results, temp)
}


pooled_results_out <- pooled_results %>%
  left_join(isquared) %>%
  left_join(sigma2)

rownames(pooled_results_out) <- NULL

saveRDS(pooled_results_out, "data/olderadult_antibody_rise_pooled_neuts_correlates.rds")

###################################################################

# filter to IgG for forest plot pooled values
dat_foldrise_pooled <- dat_foldrise_summarised %>%
  filter(Ab_type_group == "IgG")

# include pooled values if dataset filtered to each drug
pooled_results <- NULL
isquared <- NULL
sigma2 <- NULL
drug_name <- unique(dat_foldrise_pooled$Drug)

for (i in c(2,3,6)){
  dr <- drug_name[i]
  mod_out <- rma.mv(rel_value,
                    var,
                    mods = ~  1,
                    random = ~ 1 | Study_number_ab,
                    method = 'REML',
                    data = filter(dat_foldrise_pooled, Drug == dr))

  temp <- data.frame(Drug = dr,
                     rel_value = 10^mod_out$beta[,1],
                     Ab_upper = 10^mod_out$ci.ub,
                     Ab_lower = 10^mod_out$ci.lb)
  pooled_results <- rbind(pooled_results, temp)
  temp2 <- data.frame(Drug = dr,
                      isquared =  calc.i2(mod_out))
  isquared <- rbind(isquared, temp2)
  sigma2 <- rbind(sigma2, data.frame(Drug = dr,
                                     sigma2 = round(mod_out$sigma2, 3)))
}

for (i in c(1,4,5)){
  dr <- drug_name[i]
  temp <- filter(dat_foldrise_pooled, Drug == dr) %>%
    select(Drug, rel_value, Ab_upper, Ab_lower) %>%
    mutate(rel_value = 10^rel_value,
           Ab_upper = 10^Ab_upper,
           Ab_lower = 10^Ab_lower)

  pooled_results <- rbind(pooled_results, temp)
}


pooled_results_out <- pooled_results %>%
  left_join(isquared) %>%
  left_join(sigma2)

rownames(pooled_results_out) <- NULL

saveRDS(pooled_results_out, "data/olderadult_antibody_rise_pooled_IgG.rds")
