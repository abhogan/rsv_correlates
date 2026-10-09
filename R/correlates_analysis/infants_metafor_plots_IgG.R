maxab <- 10^2.7 # upper limit x-axis antibody scale
ab_vect <- log10(c(seq(1,10,by=0.1),11:maxab))

option <- ""
dat_raw <- readRDS(paste0("data/infants_RR_data_for_model_fit", option, "_IgG.rds")) %>%
  mutate(log10Ab = log10(rel_value))

dat_RR <- readRDS(paste0("models/infants_metafor_mod", option, "_datRR_IgG.rds")) %>%
  mutate(log10Ab = log10(rel_value))

###########################################################
# read in models
mod1 <- readRDS(paste0("models/infants", option, "_mod1_singleslope_singleint_REML_IgG.rds"))
mod2 <- readRDS(paste0("models/infants", option, "_mod2_varyslope_REML_IgG.rds"))
mod2neuts <- readRDS(paste0("models/infants", option, "_mod2_varyslope_REML.rds"))

###########################################################
# model 1 plot

preds1 <- predict(mod1, newmods = cbind(ab_vect))

preds1 <- as.data.frame(preds1) %>%
  mutate(log10Ab = ab_vect) %>%
  mutate(Classification = "SYMPTOMATIC")
preds2 <- as.data.frame(preds1) %>%
  mutate(log10Ab = ab_vect) %>%
  mutate(Classification = "MODERATE")
preds3 <- as.data.frame(preds1) %>%
  mutate(log10Ab = ab_vect) %>%
  mutate(Classification = "SEVERE")

preds <- rbind(preds1, preds2, preds3) %>%
  mutate(Classification = factor(Classification, levels = c("SYMPTOMATIC", "MODERATE", "SEVERE"))) %>%
  mutate(name = "single slope, single intercept")

saveRDS(preds, paste0("models/infants_preds_", option, "_singleslope_singleint_IgG.rds"))

p <- create_RR_plot(data = dat_RR, preds = preds)
q <- create_eff_plot(data = dat_RR, preds = preds)

saveRDS(p, "models/mod1_infants_RR_IgG.rds")
saveRDS(q, "models/mod1_infants_EFF_IgG.rds")

pq <- ggarrange(p,q,nrow = 2, common.legend = T, labels = c("A", "B"), legend = "bottom",
                font.label = list(size = 22))+
  theme(legend.box = "vertical") +
  theme(plot.margin = margin(t = 10, unit = "mm"))

pq <- annotate_figure(pq,
                      fig.lab.pos = "top.left",
                      fig.lab = "Single slope and intercept model (infants and children): IgG",
                      fig.lab.size = 20,
                      fig.lab.face = "bold")
pq
ggsave("figures/correlates_model_fit/infants/infants_MOD1_IgG.png", height = 10, width = 12)

###########################################################

# model 2 plot

preds1 <- predict(mod2, newmods = cbind(ab_vect, 0,0))
preds2 <- predict(mod2, newmods = cbind(0,ab_vect,0))
preds3 <- predict(mod2, newmods = cbind(0, 0, ab_vect))

preds1 <- as.data.frame(preds1) %>%
  mutate(log10Ab = ab_vect) %>%
  mutate(Classification = "SYMPTOMATIC")
preds2 <- as.data.frame(preds2) %>%
  mutate(log10Ab = ab_vect) %>%
  mutate(Classification = "MODERATE")
preds3 <- as.data.frame(preds3) %>%
  mutate(log10Ab = ab_vect) %>%
  mutate(Classification = "SEVERE")

preds <- rbind(preds1, preds2, preds3) %>%
  mutate(Classification = factor(Classification, levels = c("SYMPTOMATIC", "MODERATE", "SEVERE"))) %>%
  mutate(name = "vary slope")

saveRDS(preds, paste0("models/infants_preds_", option, "_varyslope_IgG.rds"))

p <- create_RR_plot(data = dat_RR, preds = preds)
q <- create_eff_plot(data = dat_RR, preds = preds)


preds1n <- predict(mod2neuts, newmods = cbind(ab_vect, 0,0))
preds2n <- predict(mod2neuts, newmods = cbind(0,ab_vect,0))
preds3n <- predict(mod2neuts, newmods = cbind(0, 0, ab_vect))

preds1n <- as.data.frame(preds1n) %>%
  mutate(log10Ab = ab_vect) %>%
  mutate(Classification = "SYMPTOMATIC")
preds2n <- as.data.frame(preds2n) %>%
  mutate(log10Ab = ab_vect) %>%
  mutate(Classification = "MODERATE")
preds3n <- as.data.frame(preds3n) %>%
  mutate(log10Ab = ab_vect) %>%
  mutate(Classification = "SEVERE")

predsn <- rbind(preds1n, preds2n, preds3n) %>%
  mutate(Classification = factor(Classification, levels = c("SYMPTOMATIC", "MODERATE", "SEVERE"))) %>%
  mutate(name = "vary slope")


p <- p +
  geom_line(data = filter(predsn), aes(x = 10^log10Ab, y = exp(pred)), size = 0.5, col = "red3", linetype = "dashed") +
  geom_ribbon(data = predsn, aes(x = 10^log10Ab, ymin = exp(ci.lb), ymax = exp(ci.ub)), fill="red3", size = .1, alpha = .1)

#q <- add_spearman_values(q, data = dat_RR, use_ratio="RR", population = "infants")

saveRDS(p, "models/mod2_infants_RR_IgG.rds")
saveRDS(q, "models/mod2_infants_EFF_IgG.rds")

pq <- ggarrange(p,q,nrow = 2, common.legend = T, labels = c("A", "B"), legend = "bottom",
                font.label = list(size = 22))+
  theme(legend.box = "vertical")+
  theme(plot.margin = margin(t = 10, unit = "mm"))

pq <- annotate_figure(pq,
                      fig.lab.pos = "top.left",
                      fig.lab = "Varying slope model (infants and children): IgG",
                      fig.lab.size = 20,
                      fig.lab.face = "bold")
pq

ggsave("figures/correlates_model_fit/infants/infants_MOD2_varyslope_IgG.png", height = 10, width = 12)
