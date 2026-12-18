# Efficacy
inf_efficacy <- readRDS("figures/forest_plots/infant_efficacy.rds")
adult_efficacy <- readRDS("figures/forest_plots/adult_efficacy.rds")

efficacy <- ggarrange(inf_efficacy, adult_efficacy, ncol = 1, heights = c(1.1,1))
ggsave("figures/forest_plots/forest_plot_efficacy.png", efficacy, height = 16, width = 13.5)

ggsave("figures/forest_plots/forest_plot_efficacy.pdf", efficacy, height = 16, width = 13.5)

# Immunogenicity - neuts
mat_neuts <- readRDS("figures/forest_plots/maternal_neuts.rds")
inf_neuts <- readRDS("figures/forest_plots/infant_neuts.rds")
genadult_neuts <- readRDS("figures/forest_plots/genadult_neuts.rds")
olderadult_neuts <- readRDS("figures/forest_plots/olderadult_neuts.rds")

# Immunogenicity - IgG
mat_IgG <- readRDS("figures/forest_plots/maternal_IgG.rds")
inf_IgG <- readRDS("figures/forest_plots/infant_IgG.rds")
genadult_IgG <- readRDS("figures/forest_plots/genadult_IgG.rds")
olderadult_IgG <- readRDS("figures/forest_plots/olderadult_IgG.rds")

# Combine neuts and IgG plots
neuts_all <- ggarrange(inf_neuts, genadult_neuts, mat_neuts, olderadult_neuts, nrow = 4, heights = c(1.2, 1.3, 0.7, 2))
ggsave("figures/forest_plots/forest_plot_neuts_all_new.png", neuts_all, height = 47, width = 12)

ggsave("figures/forest_plots/forest_plot_neuts_all_new.pdf", neuts_all, height = 47, width = 12)

IgG_all <- ggarrange(inf_IgG, genadult_IgG, mat_IgG, olderadult_IgG, nrow = 4, heights = c(1, 1.5, 0.5, 1.6))
ggsave("figures/forest_plots/forest_plot_IgG_all_new.png", IgG_all, height = 35, width = 12)

ggsave("figures/forest_plots/forest_plot_IgG_all_new.pdf", IgG_all, height = 35, width = 12)
