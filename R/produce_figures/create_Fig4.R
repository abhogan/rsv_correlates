###########################################################
# combine adults and children model results
results_infants <- read_csv("results/model_fits/INFANTS_fitted_correlates_models.csv")
results_adults <- read_csv("results/model_fits/OLDERADULTS_fitted_correlates_models.csv")

results_combined <- rbind(results_infants, results_adults)

write_csv(results_combined, "results/model_fits/COMBINED_fitted_correlates_models.csv")

###########################################################
# create plots with model 2 (infants) and model 1 (adults)
inf_RR <- readRDS("models/mod2_infants_RR.rds") +
  theme(    legend.justification = "left",
            legend.box.margin = margin(l = 1, unit = "cm"),
            legend.text = element_text(size = 15)) +
  labs(col = "product (infants)")
inf_EFF <- readRDS("models/mod2_infants_EFF.rds")+
  theme(    legend.justification = "left",
            legend.box.margin = margin(l = 1, unit = "cm"),
            legend.text = element_text(size = 14))+
  labs(col = "product (infants)")

adult_RR <- readRDS("models/mod2_adults_RR.rds")+
  theme(    legend.justification = "left",
            legend.box.margin = margin(l = 1, unit = "cm"),
            legend.text = element_text(size = 14))+
  labs(col = "product (older adults)")

adult_EFF <- readRDS("models/mod2_adults_EFF.rds")+
  theme(    legend.justification = "left",
            legend.box.margin = margin(l = 1, unit = "cm"),
            legend.text = element_text(size = 14))+
  labs(col = "product (older adults)")

inf_leg <- get_legend(inf_RR)
adult_leg <- get_legend(adult_RR)

inf_RR <- inf_RR +
  theme(legend.position = "none")

adult_RR <- adult_RR +
  theme(legend.position = "none")

adult_EFF <- adult_EFF +
  theme(legend.position = "none")

inf_EFF <- inf_EFF +
  theme(legend.position = "none")

################################################################
RR_combined <- ggarrange(inf_RR, inf_leg,
                         adult_RR, adult_leg,
                         ncol = 2, nrow = 2, labels = c("A", "", "B", ""),
                font.label = list(size = 22),
                widths = c(1,0.5))+
  theme(legend.box = "vertical")+
  theme(plot.margin = margin(t = 10, unit = "mm"))

RR_combined

ggsave("figures/correlates_model_fit/FigureS5.png", height = 7, width = 12)

EFF_combined <- ggarrange(inf_EFF, inf_leg,
                         adult_EFF, adult_leg,
                         ncol = 2, nrow = 2, labels = c("A", "", "B", ""),
                         font.label = list(size = 22),
                         widths = c(1,0.5))+
  theme(legend.box = "vertical"        ) +
  theme(plot.margin = margin(t = 10, unit = "mm"))

EFF_combined

ggsave("figures/correlates_model_fit/Figure4.png", height = 7, width = 12)


ggsave("Figure4.pdf", height = 7, width = 12, device = cairo_pdf)
