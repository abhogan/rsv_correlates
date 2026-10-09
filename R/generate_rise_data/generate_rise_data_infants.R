# all infant/child immunogenicity studies
study_numbers_infant_ab <- study_numbers %>%
  # replace VAX with R in Study_number %>%
  mutate(Study_number = str_replace(Study_number, "VAX", "R")) %>%
  filter(Type == "immunogenicity",
         Adult_study == "N",
         # repeat data - do not display
         Study_number != "R21")

# read in immunogenicity data
dat <- dat_ab_raw %>%
  select(
    Study_number,
    First_author,
    Pharma,
    Drug,
    Dose_simple,
    Dose_name,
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
    Value_lower,
    Value_upper,
    Row_id,
    Placebo_row_id,
    Time0_row_id,
    Data_checked
  ) %>%
  # replace VAX with R in Study_number %>%
  mutate(Study_number = str_replace(Study_number, "VAX", "R")) %>%
  # filter to studies where efficacy data available
  filter(Study_number %in% study_numbers_infant_ab$Study_number) %>%
  mutate(Time_d = as.numeric(Time_d)) %>%
  mutate(Subjects = as.numeric(Subjects)) %>%
  filter(Age_class %in% c("infants", "children")) %>%
  # for R02 and R18 only want 120ug dose
  mutate(Dose_simple = as.numeric(Dose_simple)) %>%
  filter((Study_number == "R02" & Dose_simple %in% c(0,120)) | Study_number != "R02") %>%
  filter((Study_number == "R18" & Dose_simple %in% c(0,120) & Dose_group %in% c(0,1)) | Study_number != "R18") %>%
  # retain combined titres for R18 (rather than A and B)
  filter((Study_number == "R18" & Assay_variant == "combined A/B" )| Study_number != "R18") %>%
  # for R15 (children), report immunogenicity of the 2-high-dose strategy only (at 30 days post second dose)
  filter((Study_number == "R15" & Dose_name == "high 2 doses" & Time_d %in% c(0,60)) | Study_number != "R15") %>%
  # for R16, report immunogenicity for the 1-dose group med and 2-dose high groups (at 30 days post second dose for the 2-dose strategy, and at 30 days post first dose for the 1-dose strategy)
  filter((Study_number == "R16" & Dose_name == "high 2 doses"& Time_d %in% c(0,60)) | (Study_number == "R16" & Dose_name == "medium 1 dose" & Time_d %in% c(0,30)) | (Study_number == "R16" & Time_d %in% c(0,30,60) & Treatment_group == "placebo") | Study_number != "R16") %>%
  mutate(Name = paste0(Pharma, " ", Drug)) %>%
  mutate(Drug = if_else(Drug == "RSVPreF3", "RSVPreF3-Mat", Drug),
         Drug = if_else(Drug == "RSV fusion (F) protein nanoparticle vaccine", "ResVax", Drug),
         Drug = if_else(Drug == "RSVpreF", "Abrysvo", Drug)) %>%
  mutate(Drug_dose = Drug) %>%
  mutate(Drug_dose = if_else((Drug == "ChAd155-RSV" & Dose_name == "medium 1 dose"),
                             paste0(Drug, " (medium 1 dose)"),
                             if_else((Drug == "ChAd155-RSV" & Dose_name == "high 2 doses"),
                                     paste0(Drug, " (high 2 doses)"),
                                     Drug))) %>%
  mutate(Drug_dose_type = paste0(Drug_dose, " (", Drug_group_2, ")")) %>%
  mutate(Drug_dose_type = if_else(Drug_dose_type == "ChAd155-RSV (high 2 doses) (child vaccine)", "ChAd155-RSV (infant/child vaccine)\n   Dose: 5×10\u00B9\u2070 viral particles, 2 doses", if_else(Drug_dose_type == "ChAd155-RSV (medium 1 dose) (child vaccine)", "ChAd155-RSV (infant/child vaccine)\n   Dose: 1.5×10\u00B9\u2070 viral particles, 1 dose", Drug_dose_type))) %>%
  mutate(Group = paste0(Study_number, Age_class, Treatment_group, Dose_group, Ab_type_group)) %>%
  mutate(Group = if_else(is.na(Ab_type_group_2),
                         Group,
                         paste0(Group, Ab_type_group_2))) %>%
  mutate(assay_3 = if_else(is.na(Ab_type_group_2),
                           Ab_type_group,
                    paste0(Ab_type_group, "_", Ab_type_group_2))) %>%
  mutate(assay_3 = factor(assay_3))%>%
  filter(Drug != "clesrovimab") %>%
  unique() %>%
  mutate()

#write_csv(select(dat, Row_id), "child_ab.csv")
drug_dose_type <- select(dat, Drug, Drug_dose, Drug_dose_type) %>%
  unique() %>%
  filter(!is.na(Drug_dose))

# transform all data to log10 scale
dat <- transform_to_log10(dat)

# calculate relative to placebo at t0
dat$rel_placebo_t0_log10 <- dat$value_log10 - dat$placebo_value_t0_log10

###################################################################
# fold rise relative to time 0
dat_sub_0 <- filter(dat, Time_d %in% c(0,1), Treatment_group == "drug") %>%
  select(Row_id, value_log10, Value_lower, Value_upper, Study_number) %>%
  rename(value_t0_log10 = value_log10,
         Value_lower_t0 = (Value_lower),
         Value_upper_t0 = (Value_upper),
         Time0_row_id = Row_id) %>%
  mutate(Time0_row_id = as.numeric(Time0_row_id))

# fold rise relative to placebo
dat_sub_placebo <- filter(dat, Treatment_group == "placebo") %>%
  select(Row_id, value_log10, Value_lower, Value_upper, Study_number) %>%
  rename(value_placebo_log10 = value_log10,
         Value_lower_placebo = (Value_lower),
         Value_upper_placebo = (Value_upper),
         Placebo_row_id = Row_id) %>%
  mutate(Placebo_row_id = as.numeric(Placebo_row_id))

###################################################################
# combine data on fold rise relative to placebo and time0
dat_foldrise <- dat %>%
  filter(Treatment_group != "placebo") %>%
  # for maternal vaccination infants, want fold-rise relative to placebo at time 0 only
  filter((Drug_group_2 == "maternal vaccine" & Age_class == "infants" & Time_rel_to == "birth" & Time_d == 0) | (Drug_group_2 %in% c("monoclonal", "child vaccine"))) %>%
  mutate(Time0_row_id = as.numeric(Time0_row_id),
         Placebo_row_id = as.numeric(Placebo_row_id),
         Dose_simple = as.numeric(Dose_simple)) %>%
  select(Row_id,
         Study_number,
         First_author,
         Pharma,
         Drug,
         Drug_group,
         Drug_group_2,
         Drug_dose,
         Drug_dose_type,
         Group,
         Dose_simple,
         Subjects,
         Age_class,
         Ab_type_group,
         Ab_type_group_2,
         Time_d,
         Dose_group,
         Dose_name,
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
  group_by(Study_number, Group, Dose_simple) %>%
  # if maternal vaccine group, retain only the value at time 0 (already filtered above), else retain first timepoint that is at least 7 days following immunisation
  filter((Drug_group_2 == "maternal vaccine" & Age_class == "infants" & Time_d == 0) | (Drug_group_2 %in% c("monoclonal", "child vaccine") & Time_d >= 6)) %>%
  filter((Drug_group_2 == "maternal vaccine" & Age_class == "infants" & Time_d == 0) | (Drug_group_2 %in% c("monoclonal", "child vaccine") & Time_d == min(Time_d))) %>%
  #filter(fold_rise_rel_placebo_log10 == max(fold_rise_rel_placebo_log10, na.rm = T)) %>%
  ungroup() %>%
  # rename
  mutate(rel_value = fold_rise_rel_placebo_log10) %>%
  # if placebo exists, use upper and lower bounds of placebo, else use upper and lower bounds of value at t0
  mutate(Value_lower_placebo_temp = if_else(!is.na(placebo_value_log10), Value_lower_placebo, Value_lower_t0),
         Value_upper_placebo_temp = if_else(!is.na(placebo_value_log10), Value_upper_placebo, Value_upper_t0),
         Value_placebo_temp = if_else(!is.na(placebo_value_log10), placebo_value_log10, value_t0_log10))%>%
  select(Row_id, Study_number, First_author, Pharma, Drug, Drug_group,Drug_dose, Drug_dose_type, Drug_group_2, Dose_simple, Age_class, Dose_group, Dose_name,Ab_type_group, Ab_type_group_2, Subjects, Time_d, value_log10, value_t0_log10, rel_value, Value_placebo_temp, Value_lower_placebo_temp, Value_upper_placebo_temp, Value_lower, Value_upper) %>%
  # # convert to log scale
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
  select(-c(placebo_sd, Value_sd, placebo_var, Value_var, Total_var, Total_sd, Mean, Value_placebo_temp, Value_lower_placebo_temp, Value_upper_placebo_temp))

# # get drug value at time 0 and attach
# dat_sub_0 <- filter(dat, Time_d == 0) %>%
#   select(-Time_d, -Subjects) %>%
#   select(-c(Placebo_value_t0, placebo_value_log10, placebo_value_t0_log10, Value, Placebo_value, rel_placebo_t0_log10)) %>%
#   rename(value_t0_log10 = value_log10)
#
# dat_new <- dat %>%
#   left_join(dat_sub_0) %>%
#   mutate(Row_id = as.numeric(Row_id),
#          Placebo_row_id = as.numeric(Placebo_row_id))
#
# dat_new_placebo <- dat_new %>%
#   filter(Treatment_group == "placebo") %>%
#   select(Row_id, Value_lower, Value_upper) %>%
#   rename(Placebo_row_id = Row_id,
#          Placebo_lower = Value_lower,
#          Placebo_upper = Value_upper)
#
# # Calculate the fold increase as relative to the placebo at the same timepoint.
# # for monoclonals, and child vaccine, we want the max fold rise relative to placebo
# dat_rel_placebo_monoclonal <- dat_new %>%
#   filter(Treatment_group == "drug",
#          Drug_group_2 %in% c("child vaccine", "monoclonal")) %>%
#   mutate(fold_rise_rel_placebo_log10 = value_log10 - placebo_value_log10) %>%
#   # retain maximum rise
#   group_by(Study_number, Group) %>%
#   filter(fold_rise_rel_placebo_log10 == max(fold_rise_rel_placebo_log10)) %>%
#   ungroup() %>%
#   mutate(rel_value=fold_rise_rel_placebo_log10 )
#
# # for maternal vaccine group (infants), want fold rise relative to placebo at time 0
# dat_rel_placebo_vacc <- dat_new %>%
#   filter(Treatment_group == "drug",
#          Drug_group_2 == "maternal vaccine",
#          Time_d == 0) %>%
#   mutate(fold_rise_rel_placebo_log10 = value_log10 - placebo_value_log10) %>%
#   mutate(rel_value = fold_rise_rel_placebo_log10)
#
# # combine and include CIs on fold rise
# dat_foldrise = rbind(dat_rel_placebo_monoclonal, dat_rel_placebo_vacc) %>%
#     left_join(dat_new_placebo) %>%
#     # convert to log10 scale
#     mutate(Placebo_value = log10(Placebo_value),
#            Placebo_lower = log10(as.numeric(Placebo_lower)),
#            Placebo_upper = log10(as.numeric(Placebo_upper)),
#            Value = log10(Value),
#            Value_lower = log10(as.numeric(Value_lower)),
#            Value_upper = log10(as.numeric(Value_upper))) %>%
#     # calculate upper and lower bounds on fold rise of Ab titre
#     mutate(Placebo_sd = (Placebo_upper - Placebo_value)/1.96,
#            Value_sd = (Value_upper - Value)/1.96,
#            Placebo_var = Placebo_sd^2,
#            Value_var = Value_sd^2,
#            Total_var = (Placebo_var + Value_var),
#            Total_sd = sqrt(Total_var),
#            Mean = Value - Placebo_value,
#            lower = Mean-1.96*Total_sd,
#            upper = Mean+1.96*Total_sd,
#            var = Total_var)

saveRDS(dat_foldrise, "R/generate_rise_data/temp/infant_child_antibody_rise.rds")

###################################################################

# summarise over A and B
dat_foldrise_summarised <- dat_foldrise %>%
  rename(Study_number_ab = Study_number) %>%
  select(Study_number_ab, Pharma, Drug, Dose_simple, Drug_dose, Drug_dose_type,
         Drug_group, Drug_group_2, Age_class, Ab_type_group, Ab_type_group_2, rel_value, Dose_group, Subjects, First_author, Age_class, var) %>%
  mutate(Dose_simple = as.numeric(Dose_simple)) %>%
  group_by(Study_number_ab, Pharma, Drug, Dose_simple, Drug_dose, Drug_dose_type, Dose_group, Drug_group, Drug_group_2, Age_class, Ab_type_group, First_author) %>%
  # also going to summarise over the two Clesrovimab groups
  mutate(Dose_group = if_else(Study_number_ab == "R154", 1, Dose_group)) %>%
  mutate(Subjects = as.numeric(Subjects)) %>%
  mutate(weights = Subjects/sum(Subjects)) %>%
  # summarise on log10 scale across neuts A/B where needed
  summarise(rel_value = weighted.mean(rel_value, Subjects),
            var = sum(weights^2*var), # using var(w_1X + w_2Y) = w_1^2Var(X) + w_2^2Var(Y)
            sd = sqrt(var),
            Ab_lower = rel_value-1.96*sd,
            Ab_upper = rel_value+1.96*sd,
            Subjects = mean(Subjects)) %>%
  ungroup() %>%
  select(-Age_class) %>%
  arrange(desc(Ab_type_group), Drug, First_author)

# save the data to generate the pooled values for the forest plots
saveRDS(dat_foldrise_summarised, "R/generate_rise_data/temp/infant_antibody_rise_summarised.rds")

###################################################################

# filter to neuts for forest plot and correlates pooled values
dat_foldrise_correlates <- dat_foldrise_summarised %>%
  filter(Ab_type_group == "neutralising")

# include pooled values if dataset filtered to each drug
pooled_results <- NULL
isquared <- NULL
sigma2 <- NULL
drug_name <- unique(dat_foldrise_correlates$Drug_dose)

for (i in c(1,2,6,7)){
  dr <- drug_name[i]
  mod_out <- rma.mv(rel_value,
                    var,
                    mods = ~  1,
                    random = ~ 1 | Study_number_ab,
                    method = 'REML',
                    data = filter(dat_foldrise_correlates, Drug_dose == dr))

  temp <- data.frame(Drug_dose = dr,
                     rel_value = 10^mod_out$beta[,1],
                     Ab_upper = 10^mod_out$ci.ub,
                     Ab_lower = 10^mod_out$ci.lb)
  pooled_results <- rbind(pooled_results, temp)
  temp2 <- data.frame(Drug_dose = dr,
                      isquared =  calc.i2(mod_out))
  isquared <- rbind(isquared, temp2)
  sigma2 <- rbind(sigma2, data.frame(Drug_dose = dr,
                                     sigma2 = round(mod_out$sigma2, 3)))
}

for (i in c(3,4,5)){
  dr <- drug_name[i]
  temp <- filter(dat_foldrise_correlates, Drug_dose == dr) %>%
    select(Drug_dose, rel_value, Ab_upper, Ab_lower) %>%
    mutate(rel_value = 10^rel_value,
           Ab_upper = 10^Ab_upper,
           Ab_lower = 10^Ab_lower)

  pooled_results <- rbind(pooled_results, temp)
}


pooled_results_out <- pooled_results %>%
  left_join(isquared) %>%
  left_join(sigma2) %>%
  left_join(drug_dose_type)

rownames(pooled_results_out) <- NULL

saveRDS(pooled_results_out, "data/infant_antibody_rise_pooled_neuts.rds")

###################################################################

# filter to IgG for forest plot pooled values
dat_foldrise_pooled <- dat_foldrise_summarised %>%
  filter(Ab_type_group == "IgG")

# include pooled values if dataset filtered to each drug
pooled_results <- NULL
isquared <- NULL
sigma2 <- NULL
drug_name <- unique(dat_foldrise_pooled$Drug_dose)

for (i in c(1,4,5)){
  dr <- drug_name[i]
  mod_out <- rma.mv(rel_value,
                    var,
                    mods = ~  1,
                    random = ~ 1 | Study_number_ab,
                    method = 'REML',
                    data = filter(dat_foldrise_pooled, Drug_dose == dr))

  temp <- data.frame(Drug_dose = dr,
                     rel_value = 10^mod_out$beta[,1],
                     Ab_upper = 10^mod_out$ci.ub,
                     Ab_lower = 10^mod_out$ci.lb)
  pooled_results <- rbind(pooled_results, temp)
  temp2 <- data.frame(Drug_dose = dr,
                      isquared =  calc.i2(mod_out))
  isquared <- rbind(isquared, temp2)
  sigma2 <- rbind(sigma2, data.frame(Drug_dose = dr,
                                     sigma2 = round(mod_out$sigma2, 3)))
}

for (i in c(2,3)){
  dr <- drug_name[i]
  temp <- filter(dat_foldrise_pooled, Drug_dose == dr) %>%
    select(Drug_dose, rel_value, Ab_upper, Ab_lower)%>%
    mutate(rel_value = 10^rel_value,
           Ab_upper = 10^Ab_upper,
           Ab_lower = 10^Ab_lower)

  pooled_results <- rbind(pooled_results, temp)
}


pooled_results_out <- pooled_results %>%
  left_join(isquared) %>%
  left_join(sigma2) %>%
  left_join(drug_dose_type)

rownames(pooled_results_out) <- NULL

saveRDS(pooled_results_out, "data/infant_antibody_rise_pooled_IgG.rds")
