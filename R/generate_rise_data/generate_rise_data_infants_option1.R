# option 1:
# rise between t0 and maximum titre, in drug group, for maternal group (vaccine), and infant group (monoclonal)

# all infant/child immunogenicity studies
study_numbers_infant_ab <- study_numbers %>%
  # replace VAX with R in Study_number %>%
  mutate(Study_number = str_replace(Study_number, "VAX", "R")) %>%
  filter(Type == "immunogenicity",
         Measured_in %in% c("infants", "maternal", "children"),
         Link_to_efficacy_option1 == "Y")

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
    Time0_row_id
  ) %>%
  # replace VAX with R in Study_number %>%
  mutate(Study_number = str_replace(Study_number, "VAX", "R")) %>%
  # filter to studies where efficacy data available
  filter(Study_number %in% study_numbers_infant_ab$Study_number) %>%
  mutate(Time_d = as.numeric(Time_d)) %>%
  mutate(Subjects = as.numeric(Subjects)) %>%
  filter(Age_class %in% c("infants", "children", "maternal")) %>%
  # for R92, want to use "delivery" as the time point for the maternal group, not "administration"
  mutate(Time_rel_to = if_else(Row_id %in% c(1883, 1885), "administration", Time_rel_to)) %>%
  mutate(Time_d = if_else(Row_id %in% c(1883, 1885), 30, Time_d)) %>%
  # for maternal vaccine, want relative to administration of vaccine in maternal group; for monoclonal and child vaccine, want infant or child group
  filter((Drug_group_2 == "maternal vaccine" & Age_class == "maternal" & Time_rel_to == "administration") | (Drug_group_2 %in% c("monoclonal", "child vaccine"))) %>%
  # for R02 and R18 only want 120ug dose
  mutate(Dose_simple = as.numeric(Dose_simple)) %>%
  filter((Study_number == "R02" & Dose_simple %in% c(0,120)) | Study_number != "R02") %>%
  filter((Study_number == "R18" & Dose_simple %in% c(0,120) & Dose_group %in% c(0,1)) | Study_number != "R18") %>%
  # retain combined titres for R18 (rather than A and B)
  filter((Study_number == "R18" & Assay_variant == "combined A/B" )| Study_number != "R18") %>%
  # for R15 (children), report immunogenicity of the 2-high-dose strategy only
  filter((Study_number == "R15" & Dose_name == "high 2 doses") | Study_number != "R15") %>%
  # for R16, report immunogenicity for the 1-dose group med and 2-dose high groups
  filter((Study_number == "R16" & Dose_name == "high 2 doses") | (Study_number == "R16" & Dose_name == "medium 1 dose") | (Study_number == "R16" & Time_d %in% c(0,30,60) & Treatment_group == "placebo") | Study_number != "R16") %>%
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
  mutate(Drug_dose_type = if_else(Drug_dose_type == "ChAd155-RSV high 2 doses (child vaccine)", "ChAd155-RSV (infant/child vaccine)\n   Dose: 5×10\u00B9\u2070 viral particles, 2 doses", Drug)) %>%
  mutate(Drug_dose_type = if_else(Drug_dose_type == "ChAd155-RSV medium 1 dose (child vaccine)", "ChAd155-RSV (infant/child vaccine)\n   Dose: 1.5×10\u00B9\u2070 viral particles, 1 dose", Drug)) %>%
  mutate(Group = paste0(Study_number, Age_class, Treatment_group, Dose_group, Ab_type_group)) %>%
  mutate(Group = if_else(is.na(Ab_type_group_2),
                         Group,
                         paste0(Group, Ab_type_group_2))) %>%
  mutate(assay_3 = if_else(is.na(Ab_type_group_2),
                           Ab_type_group,
                    paste0(Ab_type_group, "_", Ab_type_group_2))) %>%
  mutate(assay_3 = factor(assay_3)) %>%
  # filter R18 as no time 0 in maternal group
  filter(Study_number != "R18")


#write_csv(select(dat, Row_id), "child_ab.csv")


#write_csv(select(dat, Row_id), "child_ab.csv")
drug_dose_type <- select(dat, Drug, Drug_dose, Drug_dose_type) %>%
  unique() %>%
  filter(!is.na(Drug_dose))

# transform all data to log10 scale
dat <- transform_to_log10(dat)

# calculate relative to placebo at t0
dat$rel_placebo_t0_log10 <- dat$value_log10 - dat$placebo_value_t0_log10

# get drug value at time 0 and attach
dat_sub_0 <- filter(dat, Time_d == 0, Treatment_group == "drug") %>%
  select(Row_id, value_log10, Value_lower, Value_upper, Study_number) %>%
  rename(value_t0_log10 = value_log10,
         Value_lower_t0 = Value_lower,
         Value_upper_t0 = Value_upper,
         Time0_row_id = Row_id) %>%
  mutate(Time0_row_id = as.numeric(Time0_row_id))

dat_new <- dat %>%
  mutate(Time0_row_id = as.numeric(Time0_row_id)) %>%
  left_join(dat_sub_0) %>%
  # fold rise relative to drug at time 0
  mutate(rel_value = value_log10 - value_t0_log10) %>%
  #only keep drug values
  filter(Treatment_group == "drug") %>%
  # keep maximum
  group_by(Study_number, Group, Drug_dose) %>%
 # filter(rel_value == max(rel_value, na.rm = T)) %>%
  filter(Time_d>=6) %>%
  filter(Time_d == min(Time_d)) %>%
  ungroup() %>%
  mutate(Value_lower_t0 = as.numeric(Value_lower_t0),
         Value_upper_t0 = as.numeric(Value_upper_t0),
         Value_lower = as.numeric(Value_lower),
         Value_upper = as.numeric(Value_upper))

## need to add in the AZ values manually as fold-rise reported in study
dat_new_AZ <- dat_new %>%
  filter(Study_number == "R14")

dat_new <- dat_new %>%
  filter(Study_number != "R14") %>%
  # calculate upper and lower bounds on fold rise of Ab titre
  mutate(t0_sd = (Value_upper_t0 - value_t0_log10)/1.96,
         Value_sd = (Value_upper - value_log10)/1.96,
         t0_var = t0_sd^2,
         Value_var = Value_sd^2,
         Total_var = (t0_var + Value_var),
         Total_sd = sqrt(Total_var),
         Mean = rel_value,
         lower = Mean-1.96*Total_sd,
         upper = Mean+1.96*Total_sd,
         var = Total_var) %>%
  select(-c(t0_sd, Value_sd, t0_var, Value_var, Total_var, Total_sd, Mean))

# include additional value where CIs were reported in paper for the fold rise
AZ <- AZ_opt1_value %>%
  mutate(median = log10(median),
         lower = log10(lower),
         upper = log10(upper),
         sd = (upper-median)/1.96,
         var = sd^2) %>%
  rename(Study_number = Study_number_ab) %>%
  select(Study_number, Ab_type_group, Dose_simple, lower, upper, var)

dat_new_AZ2 <- left_join(dat_new_AZ, AZ, by = c("Study_number", "Ab_type_group", "Dose_simple"))
dat_foldrise <- rbind(dat_new, dat_new_AZ2)

saveRDS(dat_foldrise, "R/generate_rise_data/temp/infant_child_antibody_rise_option1.rds")

###################################################################

# summarise over A and B
dat_foldrise_summarised <- dat_foldrise %>%
  rename(Study_number_ab = Study_number) %>%
  select(Study_number_ab, Pharma, Drug, Dose_simple, Drug_dose, Drug_dose_type,
         Drug_group, Drug_group_2, Age_class, Ab_type_group, Ab_type_group_2, rel_value, Dose_group, Subjects, First_author, var) %>%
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

# filter to relevant immunogenicity studies for correlates analysis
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
    select(Drug_dose, rel_value, Ab_upper, Ab_lower)

  pooled_results <- rbind(pooled_results, temp)
}


pooled_results_out <- pooled_results %>%
  left_join(isquared) %>%
  left_join(sigma2)

rownames(pooled_results_out) <- NULL

saveRDS(pooled_results_out, "data/infant_antibody_rise_pooled_neuts_option1.rds")
