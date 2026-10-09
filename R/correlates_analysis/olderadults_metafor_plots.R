maxab <- 10^2.5 # upper limit x-axis antibody scale
ab_vect <- log10(c(seq(1,10,by=0.1),11:maxab))

option <- ""
sev_levels <- c("1 symptom", "2 symptoms", "3 symptoms")

dat_RR <- readRDS("models/adults_metafor_mod_datRR.rds") %>%
  mutate(Classification = Classification_3) %>%
  mutate(Classification = factor(tolower(Classification), levels = sev_levels)) %>%
  arrange(Classification) %>%
  mutate(Classification_3 = factor(tolower(Classification_3), levels = sev_levels)) %>%
  arrange(Classification_3)

###########################################################
# read in models
mod1 <- readRDS("models/adults_mod1_singleslope_singleint_REML.rds")
mod2 <- readRDS("models/adults_mod2_varyslope_REML.rds")

###########################################################
# model 1 plot

preds1 <- predict(mod1, newmods = cbind(ab_vect))

preds1 <- as.data.frame(preds1) %>%
  mutate(log10Ab = ab_vect) %>%
  mutate(Classification = "1 symptom")
preds2 <- as.data.frame(preds1) %>%
  mutate(log10Ab = ab_vect) %>%
  mutate(Classification = "2 symptoms")
preds3 <- as.data.frame(preds1) %>%
  mutate(log10Ab = ab_vect) %>%
  mutate(Classification = "3 symptoms")

preds <- rbind(preds1, preds2, preds3) %>%
  mutate(Classification = factor(tolower(Classification), levels = c("1 symptom", "2 symptoms", "3 symptoms"))) %>%
  mutate(name = "single slope, single intercept") %>%
  mutate(rel_value = 10^log10Ab)

saveRDS(preds, paste0("models/adults_preds_singleslope_singleint.rds"))

# plot model and save
p <- create_RR_plot_adults(data = dat_RR, preds = preds)
q <- create_eff_plot_adults(data = dat_RR, preds = preds)

saveRDS(p, "models/mod1_adults_RR.rds")
saveRDS(q, "models/mod1_adults_EFF.rds")

pq <- ggarrange(p,q,nrow = 2, common.legend = T, labels = c("A", "B"), legend = "bottom",
                font.label = list(size = 22))+
  theme(legend.box = "vertical") +
  theme(plot.margin = margin(t = 10, unit = "mm"))

pq <- annotate_figure(pq,
                      fig.lab.pos = "top.left",
                      fig.lab = "Single slope and intercept model (older adults)",
                      fig.lab.size = 20,
                      fig.lab.face = "bold")

pq
ggsave("figures/correlates_model_fit/adults/adults_MOD1.png", plot = pq, height = 10, width = 12)

###########################################################

# model 2 plot

preds1 <- predict(mod2, newmods = cbind(ab_vect, 0,0))
preds2 <- predict(mod2, newmods = cbind(0,ab_vect,0))
preds3 <- predict(mod2, newmods = cbind(0, 0, ab_vect))

preds1 <- as.data.frame(preds1) %>%
  mutate(log10Ab = ab_vect) %>%
  mutate(Classification = "1 symptom")
preds2 <- as.data.frame(preds2) %>%
  mutate(log10Ab = ab_vect) %>%
  mutate(Classification = "2 symptoms")
preds3 <- as.data.frame(preds3) %>%
  mutate(log10Ab = ab_vect) %>%
  mutate(Classification = "3 symptoms")

preds <- rbind(preds1, preds2, preds3) %>%
  mutate(Classification = factor(Classification, levels = c("1 symptom", "2 symptoms", "3 symptoms"))) %>%
  mutate(name = "vary slope") %>%
  mutate(rel_value = 10^log10Ab)

saveRDS(preds, "models/adults_preds_varyslope.rds")

p <- create_RR_plot_adults(data = dat_RR, preds = preds)
q <- create_eff_plot_adults(data = dat_RR, preds = preds)
q <- add_spearman_values(q, data = dat_RR, use_ratio="RR", population = "adults")
q
saveRDS(p, "models/mod2_adults_RR.rds")
saveRDS(q, "models/mod2_adults_EFF.rds")

pq <- ggarrange(p,q,nrow = 2, common.legend = T, labels = c("A", "B"), legend = "bottom",
                font.label = list(size = 22))+
  theme(legend.box = "vertical") +
  theme(plot.margin = margin(t = 10, unit = "mm"))

pq <- annotate_figure(pq,
                      fig.lab.pos = "top.left",
                      fig.lab = "Varying slope model (older adults)",
                      fig.lab.size = 20,
                      fig.lab.face = "bold")

pq

ggsave("figures/correlates_model_fit/adults/adults_MOD2.png", height = 10, width = 12)
