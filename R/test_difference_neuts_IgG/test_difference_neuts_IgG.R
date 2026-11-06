# We wish to compare the magnitude of the fold rise between neutralising titres and IgG.
# Read in rise data for each population group, and filter to studies that report both measures.
# Use Wilcoxson paired sign-rank test (non-parametric test) to check direction and significance of difference

library(psych)
library(bestNormalize)

# infant rise data
inf_rise <- readRDS("R/generate_rise_data/temp/infant_antibody_rise_summarised.rds") %>%
  # filter to studies that have both
  filter(Study_number_ab %in% c("R02",
                             "R14",
                             "R15",
                             "R16",
                             "R17",
                             "R22",
                             "R151")) %>%
  select(Study_number_ab, First_author, Pharma, Drug, Dose_simple, Ab_type_group, rel_value) %>%
  pivot_wider(names_from = Ab_type_group, values_from = rel_value) %>%
  rename(Study_number = Study_number_ab) %>%
  mutate(Age = "infant")

mat_rise <- readRDS("R/generate_rise_data/temp/maternal_antibody_rise_summarised.rds") %>%
  filter(Study_number_ab %in% c("R02",
                             "R17",
                             "R22",
                             "R151")) %>%
  mutate(Case = NA) %>%
  select(Study_number_ab, First_author, Pharma, Drug, Dose_simple, Ab_type_group, rel_value) %>%
  pivot_wider(names_from = Ab_type_group, values_from = rel_value) %>%
  rename(Study_number = Study_number_ab) %>%
  mutate(Age = "maternal")

gen_rise <- readRDS("R/generate_rise_data/temp/generaladult_antibody_rise_summarised.rds") %>%
  filter(Study_number_ab %in% c("R32",
                             "R34",
                             "R39",
                             "R40",
                             "R48",
                             "R52",
                             "R64",
                             "R72",
                             "R179",
                             "R188")) %>%
  select(Study_number_ab, First_author, Pharma, Drug, Dose_simple, Ab_type_group, rel_value) %>%
  pivot_wider(names_from = Ab_type_group, values_from = rel_value) %>%
  rename(Study_number = Study_number_ab) %>%
  mutate(Age = "general")

older_rise <- readRDS("R/generate_rise_data/temp/olderadult_antibody_rise_summarised.rds") %>%
  filter(Study_number_ab %in% c("R40",
                                "R46",
                                "R47",
                                "R49",
                                "R50",
                                "R52",
                                "R62",
                                "R67",
                                "R73",
                                "R88",
                                "R89",
                                "R131",
                                "R178",
                                "R186",
                                "R187",
                                "R188",
                                "R189",
                                "R191")) %>%
  select(Study_number_ab, First_author, Pharma, Drug, Dose_simple, Ab_type_group, rel_value) %>%
  pivot_wider(names_from = Ab_type_group, values_from = rel_value) %>%
  rename(Study_number = Study_number_ab) %>%
  mutate(Age = "older")

dat_all <- rbind(inf_rise,
                 mat_rise,
                 gen_rise,
                 older_rise) %>%
  mutate(difference = IgG-neutralising)

m <-(length(unique(dat_all$Study_number)))
print(paste0("Studies that report both assays: ", m))
temp <- dat_all %>%
  select(Study_number, Age)
populations <- nrow(unique(temp))

x <- nrow(dat_all %>%
  filter(difference>0))
print(paste0("Study populations: ", populations))
print(paste0("With both neuts and binding: ", x))
print(paste0("Proportion with IgG>neuts: ", round(x/populations,2)))
print(binom.test(x = 32, n = 38, p = 0.5, alternative = "two.sided"))

# hist(dat_all$difference)
# describe((dat_all$difference))
# boxplot(dat_all$difference)
# qqnorm(dat_all$difference)
# qqline(dat_all$difference)
#
# #wilcox_result <- stats::wilcox.test(dat_all$IgG, dat_all$neutralising, paired = TRUE, alternative = "two.sided", conf.int  = T)
# #print(wilcox_result)

