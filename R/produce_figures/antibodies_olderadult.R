dat <- readRDS("R/generate_rise_data/temp/olderadult_antibody_rise.rds") %>%
  mutate(Drug = paste0(Drug, " (", Drug_group_2, ")")) %>%
  mutate(Drug = if_else(Drug == "Ad26.RSV.preF-RSV preF protein (adult vaccine)", "Ad26.RSV.preF-RSV preF protein\n(adult vaccine)", Drug))

drug <- sort(unique(dat$Drug))

metadata <- study_numbers %>%
  # replace VAX with R in Study_number %>%
  mutate(Study_number = str_replace(Study_number, "VAX", "R")) %>%
  select(Study_number, First_author, Year) %>%
  unique() %>%
  rename(Study_number_ab = Study_number)

dat <- dat %>%
  left_join(metadata,by = join_by(Study_number_ab, First_author))

# read in pooled values
pooled_data <- readRDS("data/olderadult_antibody_rise_pooled_neuts.rds")
rownames(pooled_data) <- NULL
###################################################################

# Filter to data from antibodies dataframe that we want to plot
dat_to_plot <- dat %>%
  filter(Ab_type_group == "neutralising") %>%
  mutate(Ab_type_group = paste0(Ab_type_group, " ", Ab_type_group_2)) %>%
  mutate(First_author_year = paste0(First_author, " ", Year)) %>%
  select(First_author_year, Drug, Subjects, Ab_type_group, rel_value, lower, upper) %>%
  mutate(Pooled = "N") %>%
  rename(mean = rel_value) %>%
  mutate(mean = 10^mean,
         lower = 10^lower,
         upper = 10^upper)

# Combined with pooled estimate for each level of pharma
pooled <- pooled_data %>%
  mutate(First_author_year = "Pooled estimate",
         Subjects = NA,
         Ab_type_group = NA,
         mean = rel_value,
         lower = Ab_lower,
         upper = Ab_upper,
         Pooled = "Y") %>%
  select(Drug, First_author_year, Subjects, Ab_type_group, mean, lower, upper, Pooled)

dat_to_plot <- rbind(dat_to_plot, pooled) %>%
  arrange(Drug, Pooled, First_author_year, .locale = "en") %>%
  select(-Pooled)

# Add empty rows for the group names
dt <- dat_to_plot %>%
  group_by(Drug) %>%
  group_map(~ add_group_rows(.x), .keep = T) %>%
  bind_rows() %>%
  arrange(Drug, .locale = "en") %>%
  select(-Drug)

# identify row numbers that are the pharma headings
pharma_row_nums <- which(dt$First_author_year == "Insert severity here")

# identify row numbers for pooled results
pool_row_nums <- which(dt$First_author_year == "Pooled estimate")

# logical vector indicating which rows are pooled
pooled_vec <- rep(F, nrow(dt))
pooled_vec[pool_row_nums] <- T

# Include the severity groups
dt$First_author_year[pharma_row_nums] <- drug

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

# Rename columns and remove the NAs
dt <- dt %>%
  rename(Study = First_author_year)

dt <- dt %>%
  mutate(Ab_type_group = as.character(Ab_type_group),
         Subjects = as.character(Subjects)) %>%
  mutate_if(is.character, ~replace(., is.na(.), "")) %>%
  mutate(Ab_type_group = if_else(Ab_type_group == "neutralising NA", "neutralising", Ab_type_group)) %>%
  rename(Measure = Ab_type_group)


colnames(dt)[1:3] <- c("Study                                                             +",
                       "Subjects",
                       "Measure                              +")
colnames(dt)[8] <- "Fold-rise [95% CI]     +"

# Create the plot
p <- forestploter::forest(dt[,c(1,3,2,7:8)],
            est = dt$mean,
            lower = dt$lower,
            upper = dt$upper,
            ci_column = 4,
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
               row = c(pool_row_nums),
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

# Filter to data from antibodies dataframe that we want to plot
dat_to_plot <- dat %>%
  filter(Ab_type_group == "IgG") %>%
  mutate(Ab_type_group = paste0(Ab_type_group, " ", Ab_type_group_2)) %>%
  mutate(First_author_year = paste0(First_author, " ", Year)) %>%
  select(First_author_year, Drug, Subjects, Ab_type_group, rel_value, lower, upper) %>%
  mutate(Pooled = "N") %>%
  rename(mean = rel_value)%>%
  mutate(mean = 10^mean,
         lower = 10^lower,
         upper = 10^upper)

# Combined with pooled estimate for each level of pharma
pooled_data %>%
  filter(Ab_type_group == "IgG") %>%
  mutate(First_author_year = "Pooled estimate",
         Subjects = NA,
         Ab_type_group = NA,
         mean = rel_value,
         lower = Ab_lower,
         upper = Ab_upper,
         Pooled = "Y") %>%
  select(Drug, First_author_year, Subjects, Ab_type_group, mean, lower, upper, Pooled)

dat_to_plot <- rbind(dat_to_plot, pooled) %>%
  arrange(Drug, Pooled, First_author_year, .locale = "en") %>%
  select(-Pooled)

# Add empty rows for the group names
dt <- dat_to_plot %>%
  group_by(Drug) %>%
  group_map(~ add_group_rows(.x), .keep = T) %>%
  bind_rows() %>%
  arrange(Drug, .locale = "en") %>%
  select(-Drug)

# identify row numbers that are the pharma headings
pharma_row_nums <- which(dt$First_author_year == "Insert severity here")

# identify row numbers for pooled results
pool_row_nums <- which(dt$First_author_year == "Pooled estimate")

# logical vector indicating which rows are pooled
pooled_vec <- rep(F, nrow(dt))
pooled_vec[pool_row_nums] <- T

# Include the severity groups
dt$First_author_year[pharma_row_nums] <- drug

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

# Rename columns and remove the NAs
dt <- dt %>%
  rename(Study = First_author_year)

dt <- dt %>%
  mutate(Ab_type_group = as.character(Ab_type_group),
         Subjects = as.character(Subjects)) %>%
  mutate_if(is.character, ~replace(., is.na(.), "")) %>%
  mutate(Ab_type_group = if_else(Ab_type_group == "neutralising NA", "neutralising", Ab_type_group),
         Ab_type_group = if_else(Ab_type_group == "IgG NA", "IgG", Ab_type_group)) %>%
  rename(Measure = Ab_type_group)

colnames(dt)[1:3] <- c("Study                                                             +",
                       "Subjects",
                       "Measure                               +")
colnames(dt)[8] <- "Fold-rise [95% CI]     +"

# Create the plot
p <- forestploter::forest(dt[,c(1,3,2,7:8)],
                          est = dt$mean,
                          lower = dt$lower,
                          upper = dt$upper,
                          ci_column = 4,
                          is_summary = pooled_vec,
                          ref_line = 1,
                          x_trans = "log10",
                          xlim = c(1,500),
                          ticks_at = c(1,2,5,10,20,50,100,500),
                          theme = tm)

# Make aesthetic updates to the forest plot

# Bold grouping text
g <- edit_plot(p,
               row = c(pharma_row_nums),
               gp = gpar(fontface = "bold"))

# Italicise pooled rows
g <- edit_plot(g,
               row = c(pool_row_nums),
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
