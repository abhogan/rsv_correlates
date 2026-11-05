dat_neuts <- readRDS("data/olderadult_antibody_rise_pooled_neuts.rds") %>% mutate(Ab_type_group = "neutralising")
dat_IgG <- readRDS("data/olderadult_antibody_rise_pooled_IgG.rds") %>% mutate(Ab_type_group = "IgG")

dat_pooled <- rbind(dat_neuts, dat_IgG) %>%
  arrange(Drug, Ab_type_group, .locale = "en") %>%
  mutate(Drug = paste0(Drug, " (adult vaccine)"))

dat <- readRDS("R/generate_rise_data/temp/olderadult_antibody_rise.rds") %>%
  filter(!is.na(rel_value)) %>%
  rename(Study_number = Study_number_ab) %>%
  select(Study_number, First_author, Dose_group, Drug, Drug_group_2, Ab_type_group, Ab_type_group_2, Subjects, rel_value, lower, upper)%>%
  mutate(Drug = paste0(Drug, " (adult vaccine)"))

drug <- sort(unique(dat$Drug))

metadata <- study_numbers %>%
  # replace VAX with R in Study_number %>%
  mutate(Study_number = str_replace(Study_number, "VAX", "R")) %>%
  select(Study_number, First_author, Year) %>%
  unique()

dat <- dat %>%
  left_join(metadata,by = join_by(Study_number, First_author))

drug_neuts <- dat %>%
  filter(Ab_type_group == "neutralising") %>%
  select(Drug) %>%
  unique() %>%
  arrange(Drug, .locale = "en") %>%
  pull(Drug)

drug_IgG <- dat %>%
  filter(Ab_type_group == "IgG") %>%
  select(Drug) %>%
  unique() %>%
  arrange(Drug, .locale = "en") %>%
  pull(Drug)

dat_to_plot_neuts <- dat %>%
  filter(Ab_type_group == "neutralising") %>%
  mutate(Ab_type_group = paste0(Ab_type_group, " ", Ab_type_group_2)) %>%
  mutate(First_author_year = paste0(First_author, " ", Year)) %>%
  select(First_author_year, Drug, Drug_group_2, Subjects, Ab_type_group, rel_value, lower, upper, Dose_group) %>%
  mutate(Pooled = "N") %>%
  rename(mean = rel_value) %>%
  mutate(mean = 10^mean,
         lower = 10^lower,
         upper = 10^upper) %>%
  arrange(Drug, First_author_year, .locale = "en") %>%
  # include labels for some subgroups
  mutate(First_author_year = if_else(First_author_year == "Goswami 2025" & Dose_group == 1, "Goswami 2025, Group A", First_author_year)) %>%
  mutate(First_author_year = if_else(First_author_year == "Goswami 2025" & Dose_group == 2, "Goswami 2025, Group B", First_author_year))%>%
  mutate(First_author_year = if_else(First_author_year == "Jastorff 2024" & Dose_group == 1, "Jastorff 2024, phase 3 CTM group", First_author_year)) %>%
  mutate(First_author_year = if_else(First_author_year == "Jastorff 2024" & Dose_group == 2, "Jastorff 2024, phase 2b CTM group", First_author_year)) %>%
  mutate(First_author_year = if_else(First_author_year == "vanHeesbeen 2024" & Dose_group == 1, "VanHeesbeen 2024, cohort 1", First_author_year)) %>%
  mutate(First_author_year = if_else(First_author_year == "vanHeesbeen 2024" & Dose_group == 2, "VanHeesbeen 2024, cohort 2", First_author_year)) %>%
  mutate(First_author_year = if_else(First_author_year == "vanHeesbeen 2024" & Dose_group == 3, "VanHeesbeen 2024, cohort 3", First_author_year)) %>%
  select(-Dose_group)

dat_to_plot_IgG <- dat %>%
  filter(Ab_type_group == "IgG") %>%
  mutate(Ab_type_group = paste0(Ab_type_group, " ", Ab_type_group_2)) %>%
  mutate(First_author_year = paste0(First_author, " ", Year)) %>%
  select(First_author_year, Drug, Drug_group_2, Subjects, Ab_type_group, rel_value, lower, upper, Dose_group) %>%
  mutate(Pooled = "N") %>%
  rename(mean = rel_value) %>%
  mutate(mean = 10^mean,
         lower = 10^lower,
         upper = 10^upper) %>%
  arrange(Drug, First_author_year, .locale = "en") %>%
  # include labels for some subgroups
  mutate(First_author_year = if_else(First_author_year == "Goswami 2025" & Dose_group == 1, "Goswami 2025, Group A", First_author_year)) %>%
  mutate(First_author_year = if_else(First_author_year == "Goswami 2025" & Dose_group == 2, "Goswami 2025, Group B", First_author_year)) %>%
  mutate(First_author_year = if_else(First_author_year == "Jastorff 2024" & Dose_group == 1, "Jastorff 2024, phase 3 CTM group", First_author_year)) %>%
  mutate(First_author_year = if_else(First_author_year == "Jastorff 2024" & Dose_group == 2, "Jastorff 2024, phase 2b CTM group", First_author_year)) %>%
  mutate(First_author_year = if_else(First_author_year == "vanHeesbeen 2024" & Dose_group == 1, "VanHeesbeen 2024, cohort 1", First_author_year)) %>%
  mutate(First_author_year = if_else(First_author_year == "vanHeesbeen 2024" & Dose_group == 2, "VanHeesbeen 2024, cohort 2", First_author_year)) %>%
  mutate(First_author_year = if_else(First_author_year == "vanHeesbeen 2024" & Dose_group == 3, "VanHeesbeen 2024, cohort 3", First_author_year)) %>%
  mutate(First_author_year = if_else(First_author_year == "Ferguson 2024" & Dose_group == 1, "Ferguson 2024, lot 1", First_author_year)) %>%
  mutate(First_author_year = if_else(First_author_year == "Ferguson 2024" & Dose_group == 2, "Ferguson 2024, lot 2", First_author_year)) %>%
  mutate(First_author_year = if_else(First_author_year == "Ferguson 2024" & Dose_group == 3, "Ferguson 2024, lot 3", First_author_year)) %>%
  select(-Dose_group)

###################################################################

# Create neuts forest plot

# Combined with pooled estimate for each level of drug
pooled <- dat_pooled %>%
  filter(Ab_type_group == "neutralising") %>%
  select(Drug, Ab_type_group, rel_value, Ab_lower, Ab_upper) %>%
  rename(mean = rel_value,
         lower = Ab_lower,
         upper = Ab_upper) %>%
  mutate(Drug_group_2 = NA,
         Subjects = NA,
         Ab_type_group = NA,
         Pooled = "Y",
         First_author_year = "Pooled estimate")

heterogeneity <- dat_pooled %>%
  filter(Ab_type_group == "neutralising") %>%
  mutate(heterogeneity = paste0("Heterogeneity: tau\u00B2: ", sigma2, "; I\u00B2: ", round(isquared.i2,1), "%" )) %>%
  arrange(Drug, .locale = "en")%>%
  mutate(heterogeneity = if_else(heterogeneity == "Heterogeneity: tau\u00B2: NA; I\u00B2: NA%", "", heterogeneity))

dat_to_plot_neuts2 <- rbind(dat_to_plot_neuts, pooled) %>%
  arrange(Drug, Pooled, First_author_year, .locale = "en") %>%
  select(-Pooled)

# Add empty rows for the group names
dt <- dat_to_plot_neuts2 %>%
  rename(Drug = Drug) %>%
  group_by(Drug) %>%
  group_map(~ add_group_rows_het(.x), .keep = T) %>%
  bind_rows() %>%
  arrange(Drug, .locale = "en") %>%
  select(-Drug)

# identify row numbers that are the pharma headings
pharma_row_nums <- which(dt$First_author_year == "Insert severity here")

# identify row numbers for pooled results
pool_row_nums <- which(dt$First_author_year == "Pooled estimate")

# identify row numbers that are the heterogeneity rows
heterogeneity_row_nums <- which(dt$First_author_year == "XHeterogeneity")

# logical vector indicating which rows are pooled
pooled_vec <- rep(F, nrow(dt))
pooled_vec[pool_row_nums] <- T

# Include the severity groups
dt$First_author_year[pharma_row_nums] <- drug_neuts

# Include heterogeneity results
dt$First_author_year[heterogeneity_row_nums] <- heterogeneity$heterogeneity

# determine width of CI plot column
dt$` ` <- paste(rep(" ", 30), collapse = " ")

# format the Efficacy and CI numbers column
dt$`Fold-rise [95% CI]` <- ifelse(is.na(dt$mean), "",
                                     sprintf("%.1f [%.1f, %.1f]",
                                             dt$mean,
                                             dt$lower,
                                             dt$upper))

# Indent first author if there is a number in the N column
dt$First_author_year <- ifelse(is.na(dt$Subjects),
                      dt$First_author_year,
                      paste0("   ", dt$First_author_year))

dt <- dt %>%
  mutate(Ab_type_group = as.character(Ab_type_group),
         Subjects = as.character(Subjects)) %>%
  mutate_if(is.character, ~replace(., is.na(.), "")) %>%
  mutate(Ab_type_group = if_else(Ab_type_group == "neutralising NA", "neutralising", Ab_type_group)) %>%
  rename(Measure = Ab_type_group)

# Pad out the headers so that all plots will be the same width
dt <- dt[,c(1,4,3,5:9)]
colnames(dt)[1:3] <- c("Study                                                             +",
                       "Measure                               +",
                       "Subjects")
colnames(dt)[8] <- "Fold-rise [95% CI]     +"

# Create the plot
p <- forestploter::forest(dt[,c(1:3, 7:8)],
            est = dt$mean,
            lower = dt$lower,
            upper = dt$upper,
            ci_column = 4,
            # logical vector indicating which are the summary rows
            is_summary = pooled_vec,
            ref_line = 1,
            x_trans = "log10",
            xlim = c(0.1,500),
            ticks_at = c(0.1,0.5,1,5,10,50,100,500),
            theme = tm)

# Make aesthetic updates to the forest plot

# Bold grouping text
g <- edit_plot(p,
               row = c(pharma_row_nums),
               gp = gpar(fontface = "bold"))

# Italicise pooled rows
g <- edit_plot(g,
               row = c(pool_row_nums, heterogeneity_row_nums),
               gp = gpar(fontface = "italic"))

# # Insert text at the top
g <- insert_text(g,
                 text = "D. Older adults",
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
g2 <- edit_plot(g, col = c(3,5),
                part= "body",
                which = c("text"),
               hjust = unit(1, "npc"),
               x = unit(0.9, "npc"))

# Right-align the header of some columns
g2 <- edit_plot(g2, col = c(3,5),
                which = "text",
                part = "header",
                hjust = unit(1, "npc"),
                x = unit(0.9, "npc"))

saveRDS(g2, "figures/forest_plots/olderadult_neuts.rds")

#################################################################
#################################################################

# IgG forest plot

# Combined with pooled estimate for each level of drug
pooled <- dat_pooled %>%
  filter(Ab_type_group == "IgG") %>%
  select(Drug, Ab_type_group, rel_value, Ab_lower, Ab_upper) %>%
  rename(mean = rel_value,
         lower = Ab_lower,
         upper = Ab_upper) %>%
  mutate(Drug_group_2 = NA,
         Subjects = NA,
         Ab_type_group = NA,
         Pooled = "Y",
         First_author_year = "Pooled estimate")

heterogeneity <- dat_pooled %>%
  filter(Ab_type_group == "IgG") %>%
  mutate(heterogeneity = paste0("Heterogeneity: tau\u00B2: ", sigma2, "; I\u00B2: ", round(isquared.i2,1), "%" )) %>%
  arrange(Drug, .locale = "en")%>%
  mutate(heterogeneity = if_else(heterogeneity == "Heterogeneity: tau\u00B2: NA; I\u00B2: NA%", "", heterogeneity))

dat_to_plot_IgG2 <- rbind(dat_to_plot_IgG, pooled) %>%
  arrange(Drug, Pooled, First_author_year, .locale = "en") %>%
  select(-Pooled)

# Add empty rows for the group names
dt <- dat_to_plot_IgG2 %>%
  rename(Drug = Drug) %>%
  group_by(Drug) %>%
  group_map(~ add_group_rows_het(.x), .keep = T) %>%
  bind_rows() %>%
  arrange(Drug, .locale = "en") %>%
  select(-Drug)

# identify row numbers that are the pharma headings
pharma_row_nums <- which(dt$First_author_year == "Insert severity here")

# identify row numbers for pooled results
pool_row_nums <- which(dt$First_author_year == "Pooled estimate")

# identify row numbers that are the heterogeneity rows
heterogeneity_row_nums <- which(dt$First_author_year == "XHeterogeneity")

# logical vector indicating which rows are pooled
pooled_vec <- rep(F, nrow(dt))
pooled_vec[pool_row_nums] <- T

# Include the severity groups
dt$First_author_year[pharma_row_nums] <- drug_IgG

# Include heterogeneity results
dt$First_author_year[heterogeneity_row_nums] <- heterogeneity$heterogeneity

# determine width of CI plot column
dt$` ` <- paste(rep(" ", 30), collapse = " ")

# format the Efficacy and CI numbers column
dt$`Fold-rise [95% CI]` <- ifelse(is.na(dt$mean), "",
                                  sprintf("%.1f [%.1f, %.1f]",
                                          dt$mean,
                                          dt$lower,
                                          dt$upper))

# Indent first author if there is a number in the N column
dt$First_author_year <- ifelse(is.na(dt$Subjects),
                               dt$First_author_year,
                               paste0("   ", dt$First_author_year))

dt <- dt %>%
  mutate(Ab_type_group = as.character(Ab_type_group),
         Subjects = as.character(Subjects)) %>%
  mutate_if(is.character, ~replace(., is.na(.), "")) %>%
  mutate(Ab_type_group = if_else(Ab_type_group == "IgG NA", "IgG", Ab_type_group)) %>%
  rename(Measure = Ab_type_group)

# Pad out the headers so that all plots will be the same width
dt <- dt[,c(1,4,3,5:9)]
colnames(dt)[1:3] <- c("Study                                                             +",
                       "Measure                               +",
                       "Subjects")
colnames(dt)[8] <- "Fold-rise [95% CI]     +"

# Create the plot
p <- forestploter::forest(dt[,c(1:3, 7:8)],
                          est = dt$mean,
                          lower = dt$lower,
                          upper = dt$upper,
                          ci_column = 4,
                          # logical vector indicating which are the summary rows
                          is_summary = pooled_vec,
                          ref_line = 1,
                          x_trans = "log10",
                          xlim = c(1,500),
                          ticks_at = c(1,5,10,50,100,500),
                          theme = tm)

# Make aesthetic updates to the forest plot

# Bold grouping text
g <- edit_plot(p,
               row = c(pharma_row_nums),
               gp = gpar(fontface = "bold"))

# Italicise pooled rows
g <- edit_plot(g,
               row = c(pool_row_nums, heterogeneity_row_nums),
               gp = gpar(fontface = "italic"))

# # Insert text at the top
g <- insert_text(g,
                 text = "D. Older adults",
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
g3 <- edit_plot(g, col = c(3,5),
                part= "body",
                which = c("text"),
                hjust = unit(1, "npc"),
                x = unit(0.9, "npc"))

# Right-align the header of some columns
g3 <- edit_plot(g3, col = c(3,5),
                which = "text",
                part = "header",
                hjust = unit(1, "npc"),
                x = unit(0.9, "npc"))

saveRDS(g3, "figures/forest_plots/olderadult_IgG.rds")

