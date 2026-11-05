# Quantifying the association between neutralising antibodies and protection from RSV disease in infants and adults using a systematic review and meta-analysis
# Authors: A Hogan, E Stadler, A Mitchell, D Cromer and others
# Last update: 9 October 2026

############################################

source("R/setup.R") # load required packages create directories
source("R/functions.R") # load functions
source("R/plot_setup.R") # set up plotting specifications

###############################################
### read in efficacy, antibody, study number data
dat_ab_raw <- readRDS("raw_data/dat_ab_raw.rds")
dat_efficacy_raw <- readRDS("raw_data/dat_eff_raw.rds")
study_numbers <- readRDS("raw_data/study_numbers.rds")
study_numbers_venn <- readRDS("raw_data/study_numbers_venn.rds")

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
source("R/produce_figures/antibodies_generaladult.R")
source("R/produce_figures/antibodies_maternal.R")
source("R/produce_figures/antibodies_olderadult.R")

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

############################################
### Produce IgG sensitivity analysis
############################################
source("R/correlates_analysis/infants_join_data_IgG.R")
source("R/correlates_analysis/infants_metafor_IgG.R")
source("R/correlates_analysis/infants_metafor_plots_IgG.R")

source("R/correlates_analysis/olderadults_join_data_IgG.R")
source("R/correlates_analysis/olderadults_metafor_IgG.R")
source("R/correlates_analysis/olderadults_metafor_plots_IgG.R")

source("R/produce_figures/neuts_IgG_comparison.R")
