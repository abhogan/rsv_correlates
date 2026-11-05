pooled_results <- NULL
isquared <- NULL
sigma2 <- NULL

# define the severity levels and order
sev_levels <- c("1 SYMPTOM", "2 SYMPTOMS", "3 SYMPTOMS")

# get metadata
metadata <- study_numbers %>%
  select(Study_number, First_author, Year) %>%
  unique()

# process raw efficacy data
dat_efficacy_cleaned <- dat_efficacy_raw %>%
  select(Study_number,
         First_author,
         Pharma,
         Drug,
         Drug_group_2,
         Dose_simple,
         Number_of_doses,
         Age_class,
         Classification,
         Followup_days,
         Display_forest_plot,
         Reference_num_at_risk,
         Reference_num_events,
         Intervention_num_at_risk,
         Intervention_num_events,
         Followup_days_group,
         Infection_strain,
         Strain_group,
         Row_id,
         `2nd_reviewer_check`) %>%
  filter(Age_class %in% c("older adults")) %>%
  filter(Strain_group == "C") %>%
  filter(Dose_simple != 0) %>%
  filter(!is.na(Classification)) %>%
  #consolidate the two middle severity levels
  filter(Classification %in% c("1A", "2L", "3L") | Pharma == "GSK") %>%
  mutate(Classification_3 = if_else(Classification %in% c("2L", "2A"), "2L", Classification),
         Classification_3 = factor(Classification_3, levels = c("1A", "2L", "3L"), labels = sev_levels))%>%
  # Update drug names
  mutate(Drug = if_else(Drug == "RSVPreF3", "Arexvy", Drug)) %>%
  mutate(Drug = if_else(Drug == "mRNA-1345", "mRESVIA", Drug)) %>%
  mutate(Drug = if_else(Drug == "RSVpreF", "Abrysvo", Drug)) %>%
  mutate(Classification = Classification_3) %>%
  filter(Display_forest_plot == "Y") %>%
  left_join(metadata,by = join_by(Study_number, First_author))

#write_csv(select(dat_efficacy_cleaned, Row_id), "temp/efficacy_adult.csv")

# Calculate relative risk
# apply density correction to add 0.5 to all groups within a study if events is 0
dat_efficacy <- dat_efficacy_cleaned %>%
  mutate(Intervention_num_events = if_else(Intervention_num_events == 0, 0.5, Intervention_num_events),
       Intervention_num_at_risk = if_else(Intervention_num_events == 0.5, Intervention_num_at_risk+1, Intervention_num_at_risk),
       Reference_num_events = if_else(Intervention_num_events == 0.5, Reference_num_events+0.5, Reference_num_events),
       Reference_num_at_risk = if_else(Intervention_num_events == 0.5, Reference_num_at_risk+1, Reference_num_at_risk)) %>%
  # Calculate relative risk
  mutate(RR = (Intervention_num_events/Intervention_num_at_risk / (Reference_num_events / Reference_num_at_risk))) %>%
  mutate(RR_SE = sqrt(1/Intervention_num_events - 1/Intervention_num_at_risk + 1/Reference_num_events - 1/Reference_num_at_risk)) %>%
  mutate(RR_upper = log(RR) + 1.92*RR_SE,
         RR_lower = log(RR) - 1.96*RR_SE) %>%
  # calculate Odds Ratio
  mutate(OR = (Intervention_num_events * (Reference_num_at_risk-Reference_num_events))/((Intervention_num_at_risk-Intervention_num_events)*(Reference_num_events))) %>%
  mutate(OR_SE = sqrt(1/Intervention_num_events +
                        1/(Intervention_num_at_risk-Intervention_num_events) +
                        1/Reference_num_events +
                        1/(Reference_num_at_risk-Reference_num_events))) %>%
  mutate(OR_upper = (log(OR) + 1.96*OR_SE),
         OR_lower = (log(OR) - 1.96*OR_SE)) %>%
  # calculate efficacy
  mutate(Efficacy = 1-RR,
         Eff_upper = 1-exp(RR_lower),
         Eff_lower = 1-exp(RR_upper))

write_csv(dat_efficacy, "data/olderadult_efficacy_cleaned.csv")

# additionally pool across studies if required (if multiple studies for a single vaccine)
dat_efficacy_summarised <- dat_efficacy_cleaned %>%
  mutate(Intervention_num_events = if_else(Intervention_num_events == 0, 0.5, Intervention_num_events),
         Intervention_num_at_risk = if_else(Intervention_num_events == 0.5, Intervention_num_at_risk+1, Intervention_num_at_risk),
         Reference_num_events = if_else(Intervention_num_events == 0.5, Reference_num_events+0.5, Reference_num_events),
         Reference_num_at_risk = if_else(Intervention_num_events == 0.5, Reference_num_at_risk+1, Reference_num_at_risk)) %>%
  group_by(Pharma, Drug, Drug_group_2, Number_of_doses, Age_class, Classification,
           Display_forest_plot, Infection_strain, Strain_group, Classification_3) %>%
  summarise(Reference_num_at_risk = sum(Reference_num_at_risk),
            Reference_num_events = sum(Reference_num_events),
            Intervention_num_at_risk = sum(Intervention_num_at_risk),
            Intervention_num_events = sum(Intervention_num_events)) %>%
  ungroup() %>%
  # Calculate relative risk
  mutate(RR = (Intervention_num_events/Intervention_num_at_risk / (Reference_num_events / Reference_num_at_risk))) %>%
  mutate(RR_SE = sqrt(1/Intervention_num_events - 1/Intervention_num_at_risk + 1/Reference_num_events - 1/Reference_num_at_risk)) %>%
  mutate(RR_upper = log(RR) + 1.92*RR_SE,
         RR_lower = log(RR) - 1.96*RR_SE) %>%
  # calculate Odds Ratio
  mutate(OR = (Intervention_num_events * (Reference_num_at_risk-Reference_num_events))/((Intervention_num_at_risk-Intervention_num_events)*(Reference_num_events))) %>%
  mutate(OR_SE = sqrt(1/Intervention_num_events +
                        1/(Intervention_num_at_risk-Intervention_num_events) +
                        1/Reference_num_events +
                        1/(Reference_num_at_risk-Reference_num_events))) %>%
  mutate(OR_upper = (log(OR) + 1.96*OR_SE),
         OR_lower = (log(OR) - 1.96*OR_SE)) %>%
  # calculate efficacy
  mutate(Efficacy = 1-RR,
         Eff_upper = 1-exp(RR_lower),
         Eff_lower = 1-exp(RR_upper))

dat_efficacy_summarised %>%
  filter(Pharma == "Janssen",
         Classification == "3 SYMPTOMS") %>%
  select(Efficacy, Eff_upper, Eff_lower)
write_csv(dat_efficacy_summarised, "data/olderadult_efficacy_cleaned_pooled.csv")

dat_efficacy_summarised_test <- dat_efficacy %>%
  filter(Pharma == "Janssen",
         Classification == "3 SYMPTOMS")

dat_RR <- escalc(measure="RR",
                 ai=Intervention_num_events,
                 bi=(Intervention_num_at_risk-Intervention_num_events),
                 ci=Reference_num_events,
                 di=(Reference_num_at_risk-Reference_num_events),
                 data=dat_efficacy_summarised_test)

mod_out <- rma.mv(yi,
                  vi,
                  mods = ~ 1,
                  #random = ~1 | Study_number,
                  method = 'REML',
                  data = dat_RR)

temp <- data.frame(Efficacy  = (1 - exp(mod_out$beta)) * 1,
                   Eff_lower  =  (1 - exp(mod_out$ci.ub)) * 1,
                   Eff_upper  = (1 - exp(mod_out$ci.lb)) * 1)
temp
#write_csv(select(dat_efficacy, Row_id), "efficacy_adult.csv")

###################################################################
# prepare dataframe for metafor
dat_RR <- escalc(measure="RR",
                   ai=Intervention_num_events,
                   bi=(Intervention_num_at_risk-Intervention_num_events),
                   ci=Reference_num_events,
                   di=(Reference_num_at_risk-Reference_num_events),
                   data=dat_efficacy)

for (i in c(1:3)){
  s <- sev_levels[i]
  mod_out <- rma.mv(yi,
                    vi,
                    mods = ~ 1,
                    random = ~1 | Study_number,
                    method = 'REML',
                    data = filter(dat_RR, Classification == s))

  temp <- data.frame(Classification  = s,
                     Efficacy  = (1 - exp(mod_out$beta)) * 1,
                     Eff_lower  =  (1 - exp(mod_out$ci.ub)) * 1,
                     Eff_upper  = (1 - exp(mod_out$ci.lb)) * 1)

  pooled_results <- rbind(pooled_results, temp)
  temp2 <- data.frame(Classification = s,
                      isquared =  calc.i2(mod_out))
  isquared <- rbind(isquared, temp2)
  sigma2 <- rbind(sigma2, data.frame(Classification = s,
                                     sigma2 = round(mod_out$sigma2, 3)))
}

pooled_results_out <- pooled_results
isquared_out <- isquared

rownames(pooled_results_out) <- NULL

heterogeneity <- left_join(isquared_out, sigma2) %>%
  mutate(heterogeneity = paste0("Heterogeneity: tau\u00B2: ", sigma2, "; I\u00B2: ", round(isquared.i2,1), "%" ))

# Filter to data from efficacy dataframe that we want to plot
dat_to_plot <- dat_efficacy %>%
  mutate(N = Reference_num_at_risk + Intervention_num_at_risk,
         mean = Efficacy*100,
         lower = Eff_lower*100,
         upper = Eff_upper*100) %>%
  mutate(First_author_year = paste0(First_author, " ", Year)) %>%
  select(First_author_year, Drug, Drug_group_2, Followup_days, N, mean, lower, upper, Classification) %>%
  mutate(Pooled = "N")

# Combined with pooled estimate for each level of severity
pooled <- data.frame(
  Classification = sev_levels,
  First_author_year = "Pooled estimate",
  Drug = NA,
  Drug_group_2 = NA,
  Followup_days = NA,
  N = NA,
  mean = pooled_results_out$Efficacy * 100,
  lower =  pooled_results_out$Eff_lower * 100,
  upper = pooled_results_out$Eff_upper * 100
) %>%
  mutate(Pooled = "Y")

dat_to_plot <- rbind(dat_to_plot, pooled) %>%
  arrange(Classification, Pooled, Drug, First_author_year) %>%
  select(-Pooled)

# Add empty rows for the group names
dt <- dat_to_plot %>%
  group_by(Classification) %>%
  group_map(~ add_group_rows_efficacy_het(.x)) %>%
  bind_rows()

# identify row numbers that are the severity headings
sev_row_nums <- which(dt$First_author_year == "Insert severity here")

# identify row numbers for pooled results
pool_row_nums <- which(dt$First_author_year == "Pooled estimate")

# identify row numbers that are the heterogeneity rows
heterogeneity_row_nums <- which(dt$First_author_year == "XHeterogeneity")

# logical vector indicating which rows are pooled
pooled_vec <- rep(F, nrow(dt))
pooled_vec[pool_row_nums] <- T

# Include the severity groups
dt$First_author_year[sev_row_nums] <- sev_levels

# Include heterogeneity results
dt$First_author_year[heterogeneity_row_nums] <- heterogeneity$heterogeneity

# determine width of CI plot column
dt$` ` <- paste(rep(" ", 25), collapse = " ")

# format the Efficacy and CI numbers column
dt$`Efficacy (%) [95% CI]` <- ifelse(is.na(dt$mean), "",
                                     sprintf("%.1f [%.1f, %.1f]",
                                             dt$mean,
                                             dt$lower,
                                             dt$upper))

# Indent first author if there is a number in the N column
dt$First_author_year <- ifelse(is.na(dt$N),
                      dt$First_author_year,
                      paste0("   ", dt$First_author_year))

# Rename columns and remove the NAs
dt <- dt %>%
  rename(Study = First_author_year,
         Product = Drug,
         `Follow-up\n(days)` = Followup_days) %>%
  mutate(Product = as.character(Product),
         `Follow-up\n(days)` = as.character(`Follow-up\n(days)`),
         N = as.character(N)) %>%
  mutate_if(is.character, ~replace(., is.na(.), ""))

colnames(dt)[1:5] <- c("Study                    +",
                       "Product                                    +",
                       "Type                +",
                       "+      Follow-up\n               (days)",
                       "+       N")

# Create the plot
p <- forestploter::forest(dt[,c(1:5,9:10)],
            est = dt$mean,
            lower = dt$lower,
            upper = dt$upper,
            ci_column = 6,
            is_summary = pooled_vec,
            ref_line = 0,
            xlim = c(-20, 100),
            ticks_at = c(-20, 0, 20, 40, 60, 80, 100),
            theme = tm)

# Make aesthetic updates to the forest plot

# Bold grouping text
g <- edit_plot(p,
               row = c(sev_row_nums),
               gp = gpar(fontface = "bold"))

# Italicise pooled and heterogeneity rows
g <- edit_plot(g,
               row = c(pool_row_nums, heterogeneity_row_nums),
               gp = gpar(fontface = "italic"))

# # Insert text at the top
g <- insert_text(g,
                 text = "B. Older adults",
                 col = 1,
                 part = "header",
                 gp = gpar(fontface = "bold", fontsize = 16))

g <- edit_plot(g, col = 1,
               part= "header",
               which = c("text"),
               hjust = unit(0, "npc"),
               vjust = unit(0,"npc"),
               x = unit(0, "npc"))

# Add underline at the bottom of the header
g <- add_border(g, part = "header", row = 1:2, where = "bottom")
g <- add_border(g, part = "header", row = 1, col = 2:3,
                gp = gpar(lwd = 2))

# Edit the background of pooled rows
g <- edit_plot(g, row = pool_row_nums, which = "background",
               gp = gpar(fill = "lightgreen", alpha = 0.3))
g <- edit_plot(g, row = pool_row_nums, which = "text",
               gp = gpar(col = "darkgreen"))

# justify some columns right
g2 <- edit_plot(g, col = c(4,5,7),
                part= "body",
                which = c("text"),
               hjust = unit(1, "npc"),
               x = unit(0.9, "npc"))

# Right-align the header of some columns
g2 <- edit_plot(g2, col = c(4,5,7),
                which = "text",
                part = "header",
                hjust = unit(1, "npc"),
                x = unit(0.9, "npc"))

saveRDS(g2, "figures/forest_plots/adult_efficacy.rds")
