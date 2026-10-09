# Quantifying the association between neutralising antibodies and protection from RSV disease in infants and adults using a systematic review and meta-analysis
# Authors: A Hogan, E Stadler, A Mitchell, D Cromer and others
# Last update: 9 October 2026

############################################

source("R/setup.R") # load required packages create directories
source("R/functions.R") # load functions
source("R/plot_setup.R") # set up plotting specifications

###############################################
### read in efficacy, antibody, study number data from public datasets
############################################
# set up the base directory
wd = getwd()
# remove the trailing "/"
if(!str_ends(wd,"/")){wd = str_c(wd,"/")}
# check if it starts with C:/ or if there's a username
if(startsWith(wd,"C:")){
  dir = "C:/Users/z3536469/OneDrive - UNSW"
} else {
  dir = "~/OneDrive - UNSW/Vaccine Abs and Efficacy - Documents"
}

# read in the study numbers we are using for each analysis
study_numbers <- readxl::read_xlsx(paste0(dir, "/28_RSV/Artificial_Antibodies/04_Data/02_Metadata/included_linked_studies_list_new.xlsx"), sheet = "included_vax_studies") %>%
  select(Study_number, First_author, Year, Type, Pharma, Drug, Drug_group, Adult_study, Rise, Link_to_efficacy, Link_to_efficacy_option1, Link_to_immunogenicity, Measured_in)

# read in antibody data
dat_ab_raw <- readxl::read_xlsx(paste0(dir, "/28_RSV/Artificial_Antibodies/04_Data/01_Aggregated_data/Current mastersheets/RSV_vaccine_mAB_extracted_data_mastersheet_new.xlsx"), sheet = "Mastersheet_Abs") %>%
  #filter(Data_integrity != "INCOMPLETE") %>%
  mutate(Time_d = as.numeric(Time_d),
         Subjects = as.numeric(Subjects),
         Placebo_value = as.numeric(Placebo_value),
         Placebo_value_t0 = as.numeric(Placebo_value_t0),
         Value_upper = as.numeric(Value_upper),
         Value_lower = as.numeric(Value_lower))%>%
  select(-c(Require_CIs_for_Decay, CI_comment, Code))

# read in antibody data
dat_ab_raw_2 <- readxl::read_xlsx(paste0(dir, "/28_RSV/Artificial_Antibodies/04_Data/01_Aggregated_data/Current mastersheets/RSV_vaccine_mAB_extracted_data_mastersheet_March_2026_update.xlsx"), sheet = "Mastersheet_Abs") %>%
  #filter(Data_integrity != "INCOMPLETE") %>%
  mutate(Time_d = as.numeric(Time_d),
         Subjects = as.numeric(Subjects),
         Placebo_value = as.numeric(Placebo_value),
         Placebo_value_t0 = as.numeric(Placebo_value_t0),
         Value_upper = as.numeric(Value_upper),
         Value_lower = as.numeric(Value_lower),
         Row_id = as.numeric(Row_id),
         Placebo_row_id = as.numeric(Placebo_row_id),
         Time0_row_id = as.numeric(Time0_row_id)) %>%
  select(-c(LCL_comment, UCL_comment)) %>%
  filter(Data_integrity == T) %>%
  mutate(Row_id = Row_id+2000,
         Placebo_row_id = Placebo_row_id+2000,
         Time0_row_id = Time0_row_id+2000)

  # read in efficacy data
dat_efficacy_raw <- readxl::read_xlsx(paste0(dir, "/28_RSV/Artificial_Antibodies/04_Data/01_Aggregated_data/Current mastersheets/RSV_vaccine_mAB_extracted_data_mastersheet_new.xlsx"), sheet = "Mastersheet_Efficacy") %>%
  mutate(Reference_num_at_risk = as.numeric(Reference_num_at_risk),
         Reference_num_events = as.numeric(Reference_num_events),
         Intervention_num_at_risk = as.numeric(Intervention_num_at_risk),
         Intervention_num_events = as.numeric(Intervention_num_events))

# read in additional efficacy data
dat_efficacy_raw_2 <- readxl::read_xlsx(paste0(dir, "/28_RSV/Artificial_Antibodies/04_Data/01_Aggregated_data/Current mastersheets/RSV_vaccine_mAB_extracted_data_mastersheet_March_2026_update.xlsx"), sheet = "Mastersheet_Efficacy") %>%
  mutate(Reference_num_at_risk = as.numeric(Reference_num_at_risk),
         Reference_num_events = as.numeric(Reference_num_events),
         Intervention_num_at_risk = as.numeric(Intervention_num_at_risk),
         Intervention_num_events = as.numeric(Intervention_num_events))

dat_efficacy_raw <- rbind(dat_efficacy_raw,
                          dat_efficacy_raw_2)

dat_ab_raw <- rbind(dat_ab_raw,
                    dat_ab_raw_2)

###############################################
# read in the study numbers we are using for each analysis for the venn diagram
study_numbers_venn <- readxl::read_xlsx(paste0(dir, "/28_RSV/Manuscript/Helper Files/Venn categories_20260828.xlsx"), sheet = "Sheet2")

###############################################

# use for the public version
# dat_ab_raw <- read_csv("raw_data/dat_ab_raw.csv")
# dat_efficacy_raw <- read_csv("raw_data/dat_eff_raw.csv")
# study_numbers <- read_csv("raw_data/study_numbers.csv")
# study_numbers_venn <- read_csv("raw_data/study_numbers_venn.csv")

# read in additional confidence intervals on antibody titre data for VAX14 - GMFR relative to time 0
AZ_opt1_value <- readxl::read_xlsx("raw_data/AZ_option1_values.xlsx", sheet = "Sheet1")

############################################
### Create Venn diagram of studies
############################################

source("R/produce_figures/venn.R")

############################################
### Calculate antibody rises
############################################

source("R/generate_rise_data/generate_rise_data_infants.R")
source("R/generate_rise_data/generate_rise_data_infants_option1.R")
source("R/generate_rise_data/generate_rise_data_generaladults.R")
source("R/generate_rise_data/generate_rise_data_maternal.R")
source("R/generate_rise_data/generate_rise_data_olderadults.R")

############################################
### Produce forest plots
############################################
source("R/generate_efficacy_data/efficacy_infantchild.R")
source("R/generate_efficacy_data/efficacy_olderadult.R")

source("R/produce_figures/antibodies_infantchild.R")
source("R/produce_figures/antibodies_generaladult_new.R")
source("R/produce_figures/antibodies_maternal_new.R")
source("R/produce_figures/antibodies_olderadult_new.R")

source("R/produce_figures/combined_forest_plots.R")

############################################
### Correlates analysis
############################################
source("R/correlates_analysis/infants_join_data.R")
source("R/correlates_analysis/infants_metafor.R")
source("R/correlates_analysis/infants_metafor_plots.R")
source("R/correlates_analysis/infants_multiple_imputation.R")

source("R/correlates_analysis/olderadults_join_data.R")
source("R/correlates_analysis/olderadults_metafor.R")
source("R/correlates_analysis/olderadults_metafor_plots.R")
source("R/correlates_analysis/olderadults_multiple_imputation.R")

############################################
### Produce Figure 4
############################################
source("R/produce_figures/create_Fig4.R")

############################################
### Produce Figure 5
############################################
source("R/produce_figures/create_Fig5.R")


