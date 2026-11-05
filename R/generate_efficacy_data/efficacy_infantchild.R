pooled_results <- NULL
isquared <- NULL
sigma2 <- NULL

# define the severity levels and order
sev_levels <- c("SYMPTOMATIC", "MODERATE", "SEVERE")

# get metadata
metadata <- study_numbers %>%
  select(Study_number, First_author, Year) %>%
  unique()

# process raw efficacy data
dat_efficacy <- dat_efficacy_raw %>%
  select(Study_number,
         First_author,
         Pharma,
         Drug,
         Drug_group_2,
         Dose_simple,
         Dose_name,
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
         Row_id,
         `2nd_reviewer_check`) %>%
  filter(Dose_simple != 0) %>%
  mutate(Dose_simple = as.numeric(Dose_simple)) %>%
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
         Eff_lower = 1-exp(RR_upper)) %>%
  # retain only efficacy against combined A&B strains
  filter(Infection_strain %in% c("A or B", "not reported")) %>%
  filter(Classification %in% c("HOSPITALISED", "MODERATE", "SEVERE", "SYMPTOMATIC")) %>%
  filter(Age_class %in% c("infants", "children"))  %>%
  filter(Classification %in% sev_levels | (Classification == "HOSPITALISED" & Pharma == "AstraZeneca and Sanofi")) %>%
  mutate(Classification = if_else(Classification == "HOSPITALISED", "SEVERE", Classification)) %>%
  mutate(Classification = factor(Classification, levels = sev_levels)) %>%
  # Edit pharma names
  mutate(Pharma = if_else(Pharma == "AstraZeneca and Sanofi", "AZ & Sanofi", Pharma)) %>%
  # Change drug name to ResVax
  mutate(Drug = if_else(Drug == "RSV fusion (F) protein nanoparticle vaccine", "ResVax", Drug)) %>%
  # for RSVPreF3, change drug name to RSVPreF3-Mat
  mutate(Drug = if_else(Drug== "RSVPreF3", "RSVPreF3-Mat", Drug)) %>%
  # change RSVpreF to Abrysvo
  mutate(Drug = if_else(Drug == "RSVpreF", "Abrysvo", Drug)) %>%
  mutate(Drug_dose = if_else(Drug == "ChAd155-RSV", paste0(Drug, " (", Dose_name, ")"), Drug)) %>%
  # fix drug name labels for ChAd155-RSV
  mutate(Drug_dose_label = if_else(Drug_dose == "ChAd155-RSV (high 2 doses)", "ChAd155-RSV\n   Dose: 5×10\u00B9\u2070 vp, 2 doses", if_else(Drug_dose == "ChAd155-RSV (medium 1 dose)", "ChAd155-RSV\n   Dose: 1.5×10\u00B9\u2070 vp, 1 dose", Drug_dose))) %>%
  filter(Display_forest_plot == "Y") %>%
  left_join(metadata,by = join_by(Study_number, First_author))%>%
  mutate(N = Reference_num_at_risk + Intervention_num_at_risk,
         mean = Efficacy*100,
         lower = Eff_lower*100,
         upper = Eff_upper*100) %>%
  mutate(First_author_year = paste0(First_author, " ", Year))

write_csv(dat_efficacy, "data/infantchild_efficacy_cleaned.csv")

#write_csv(select(dat_efficacy, Row_id), "temp/efficacy_child.csv")

###################################################################
# prepare dataframe for metafor
dat_RR <- escalc(measure="RR",
                 ai=Intervention_num_events,
                 bi=Intervention_num_at_risk-Intervention_num_events,
                 ci=Reference_num_events,
                 di=Reference_num_at_risk-Reference_num_events,
                 data=dat_efficacy)

# pooled values of dataset filtered to each drug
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
dat_to_plot <- dat_efficacy  %>%
  mutate(Pooled = "N") %>%
  select(First_author_year, Drug_dose_label, Drug_group_2,Followup_days, N, mean, lower, upper, Classification, Pooled)

# Combined with pooled estimate for each level of severity
pooled <- data.frame(
  Classification = pooled_results_out$Classification,
  First_author_year = "Pooled estimate",
  Drug_dose_label = NA,
  Drug_group_2 = NA,
  Followup_days = NA,
  N = NA,
  mean = pooled_results_out$Efficacy * 100,
  lower =  pooled_results_out$Eff_lower * 100,
  upper = pooled_results_out$Eff_upper * 100
) %>%
  mutate(Pooled = "Y")

dat_to_plot <- rbind(dat_to_plot, pooled) %>%
  arrange(Classification, Pooled, Drug_dose_label, First_author_year) %>%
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
         Product = Drug_dose_label,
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
            # logical vector indicating which are the summary rows
            is_summary = pooled_vec,
            ref_line = 0,
            xlim = c(-20, 100),
            ticks_at = c(-20, 0, 20, 40, 60, 80, 100),
            #footnote = "Footnote here if needed",
            theme = tm)

p
# Make aesthetic updates to the forest plot

# Bold grouping text
g <- edit_plot(p,
               row = c(sev_row_nums),
               gp = gpar(fontface = "bold"))

# Italicise pooled rows
g <- edit_plot(g,
               row = c(pool_row_nums, heterogeneity_row_nums),
               gp = gpar(fontface = "italic"))

# # Insert text at the top
g <- insert_text(g,
                 text = "A. Infants and children",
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

saveRDS(g2,"figures/forest_plots/infant_efficacy.rds")
