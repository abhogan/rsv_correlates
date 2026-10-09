######################################################################
# Now start the extra data plotting

# Make data to add on top of the plot
source("R/produce_figures/import_extra_correlate_data.R")
maxab <- 10^2.7 # upper limit x-axis antibody scale

option <- ""

for (use_ratio in c("RR")){
  # Make new plots so we can edit them ---------------------------------------
  inf_model_type = "varyslope"
  inf_EFF_data = readRDS(paste0("models/infants_metafor_mod", option, "_dat",use_ratio,".rds"))
  inf_preds = readRDS(paste0("models/infants_preds_", option,"_",inf_model_type,".rds"))
  inf_EFF_new = create_eff_plot(data = inf_EFF_data, preds = inf_preds)

  adult_model_type = "varyslope"
  adult_EFF_data = readRDS(paste0("models/adults_metafor_mod_dat",use_ratio,".rds"))
  adult_preds = readRDS(paste0("models/adults_preds_",adult_model_type,".rds"))
  adult_EFF_new = create_eff_plot_adults(data = adult_EFF_data, preds = adult_preds)


  #Create  new infant plots only with sympt and severe
  inf_EFF_data_sympt_sev_sev = filter(inf_EFF_data, Classification%in% c("SYMPTOMATIC", "SEVERE")) %>%
    mutate(Classification = ifelse(Classification=="SEVERE","MODERATE","SYMPTOMATIC")) %>%
    rbind(
      filter(inf_EFF_data, Classification%in% c("SEVERE"))
    ) %>%
    mutate(Classification = factor(Classification, levels = c("SYMPTOMATIC","MODERATE", "SEVERE")))

  #Create  new infant predictions only with sympt and severe
  inf_preds_sympt_sev_sev = filter(inf_preds, Classification%in% c("SYMPTOMATIC", "SEVERE")) %>%
    mutate(Classification = ifelse(Classification=="SEVERE","MODERATE","SYMPTOMATIC")) %>%
    rbind(
      filter(inf_preds, Classification%in% c("SEVERE"))
    ) %>%
    mutate(Classification = factor(Classification, levels = c("SYMPTOMATIC","MODERATE", "SEVERE")))

  #turn this into a plot
  inf_EFF_sympt_sev_sev  <- create_eff_plot(data = inf_EFF_data_sympt_sev_sev, preds = inf_preds_sympt_sev_sev)
  update_geom_defaults("path", list(linewidth = 0))
  al =0
  ci_width=.5
  ci_lty = "dashed"
  inf_EFF_with_data <- inf_EFF_sympt_sev_sev +
    facet_grid(~Classification, labeller = classification_names_with_data) +
    geom_ribbon(data = inf_preds_sympt_sev_sev, aes(x=10^log10Ab, ymin = 1-exp(ci.ub), ymax = 1-exp(ci.lb)), fill="grey", size = .1, alpha = .3) +
    geom_line(data = inf_preds_sympt_sev_sev, aes(x=10^log10Ab, y = 1-exp(pred)), colour="black", size = 1) +
    scale_color_manual(values = col_adults_extra, guide = F) +
    #scale_color_manual(values = extra_drug_cols, labels = drug_labels_infants_2, guide=F)+

    ggnewscale::new_scale_color() +
    scale_color_manual(name = "Natural History", values = extra_drug_cols, labels = drug_labels_infants_2, guide = "legend")+

    # Add infection and hospitalisation data
    geom_ribbon(data = dat_infants_infection, aes(x=10^log10Ab, ymin = Eff_lower, ymax = Eff_upper, fill = Pharma), size = 0, alpha = al) +
    geom_ribbon(data = dat_infants_hospitalisation, aes(x=10^log10Ab, ymin = Eff_lower, ymax = Eff_upper, fill = Pharma), size = 0, alpha = al) +
    geom_line(data = dat_infants_hospitalisation, aes(x=10^log10Ab, y = Eff, col = Pharma), size = 2) +
    geom_line(data = dat_infants_infection, aes(x=10^log10Ab, y = Eff, col = Pharma), size = 2) +

    # Add infection and hospitalisation CIs
    geom_line(data = dat_infants_infection, aes(x=10^log10Ab, y = Eff_lower, colour = Pharma), size = ci_width, lty = ci_lty) +
    geom_line(data = dat_infants_infection, aes(x=10^log10Ab, y = Eff_upper, colour = Pharma), size = ci_width, lty = ci_lty) +
    geom_line(data = dat_infants_hospitalisation, aes(x=10^log10Ab, y = Eff_lower, colour = Pharma), size = ci_width, lty = ci_lty) +
    geom_line(data = dat_infants_hospitalisation, aes(x=10^log10Ab, y = Eff_upper, colour = Pharma), size = ci_width, lty = ci_lty) +


    scale_fill_manual(name = "Natural History", values = extra_drug_cols, labels = drug_labels_infants_2)+
    ggnewscale::new_scale_color() +
    geom_point(data = dat_palivizumab, aes(x=log10Ab, y = Eff, col = Pharma, shape = Drug), size = 3, stroke = 2) +
    #geom_point(data = dat_cc, aes(x=log10Ab, y = Eff, col = Pharma, shape = Drug), size = 3, stroke = 2) +
    scale_shape_manual(values = c(4), labels = drug_labels_infants_2, guide = F) +
    #scale_color_manual(values = extra_drug_cols[c("Palivizumab","Nirsevimab - case/control")], labels = drug_labels_infants_2[c("Palivizumab","Nirsevimab - case/control")], name = "Additional data")+
    scale_color_manual(values = extra_drug_cols, labels = drug_labels_infants_2, name = "Additional data")+


    geom_errorbar(data = dat_palivizumab, aes(x = log10Ab, ymin = Eff_lower, ymax = Eff_upper, col = Pharma), width = 0.1, size = 1) +
    geom_errorbarh(data = dat_palivizumab, aes(y = Eff, xmin = log10Ab_lower, xmax = log10Ab_upper, col = Pharma), height = 0.03, size = 1) +

    #geom_errorbar(data = dat_cc, aes(x = log10Ab, ymin = Eff_lower, ymax = Eff_upper, col = Pharma), width = 0.1, size = 1) +
    #geom_errorbarh(data = dat_cc, aes(y = Eff, xmin = log10Ab_lower, xmax = log10Ab_upper, col = Pharma), height = 0.03, size = 1) +

    #geom_ribbon(data = dat_infants_infection, aes(x=10^log10Ab, y = Eff_lower, col = Pharma), size = 1, alpha = 0.6) +

    #labs(colour = "Additional data") +
    #labs(fill = "Natural History", color = "Natural History") +
    scale_y_continuous(breaks = c(0,.25,.5,.75,1), labels = percent) +
    coord_cartesian(ylim = c(-.2,1), expand = T)

  #print(inf_EFF_with_data)


  inf_leg_data <- get_legend(inf_EFF_with_data)

  inf_EFF_with_data <- inf_EFF_with_data+
    theme(legend.position = "none")

  adult_EFF_with_data <- adult_EFF_new +
    geom_ribbon(data = adult_preds, aes(x=10^log10Ab, ymin = 1-exp(ci.ub), ymax = 1-exp(ci.lb)), fill="grey", size = 0.1, alpha = .3) +
    geom_line(data = adult_preds, aes(x=10^log10Ab, y = 1-exp(pred)), colour="black", size = 1) +
    scale_color_manual(values = col_adults_extra, guide = F)+

    ggnewscale::new_scale_color() +

    geom_ribbon(data = dat_adults_correlates, aes(x=10^log10Ab, ymin = EffB_lower, ymax = EffB_upper, fill = "EffB"), size = 0, alpha = al) +
    geom_ribbon(data = dat_adults_correlates, aes(x=10^log10Ab, ymin = EffA_lower, ymax = EffA_upper, fill = "EffA"), size = 0, alpha = al) +
    geom_line(data = dat_adults_correlates, aes(x=10^log10Ab, y = EffA, colour = "EffA"),linewidth=2) +
    geom_line(data = dat_adults_correlates, aes(x=10^log10Ab, y = EffB, colour = "EffB"),linewidth=2) +
    geom_line(data = dat_adults_correlates, aes(x=10^log10Ab, y = EffA_lower, colour = "EffA"), size = ci_width, lty = ci_lty) +
    geom_line(data = dat_adults_correlates, aes(x=10^log10Ab, y = EffB_lower, colour = "EffB"), size = ci_width, lty = ci_lty) +
    geom_line(data = dat_adults_correlates, aes(x=10^log10Ab, y = EffA_upper, colour = "EffA"), size = ci_width, lty = ci_lty) +
    geom_line(data = dat_adults_correlates, aes(x=10^log10Ab, y = EffB_upper, colour = "EffB"), size = ci_width, lty = ci_lty) +

    scale_fill_manual(values = c("EffA"="palegreen1","EffB"="seagreen4"), labels = c("EffA"="Ma et. al. (RSV-A)","EffB"="Ma et. al. (RSV-B)"), guide = F)+
    scale_colour_manual(values = c("EffA"="palegreen1","EffB"="seagreen4"), labels = c("EffA"="Ma et. al. (RSV-A)","EffB"="Ma et. al. (RSV-B)", guide = "legend"))+

    labs(colour = "Individual Correlates") +
    scale_y_continuous(breaks = c(0,.25,.5,.75,1), labels = percent) +
    coord_cartesian(ylim = c(-.2,1), expand = T)

  update_geom_defaults("path", list(linewidth = 0.5))

  adult_leg_with_data <- get_legend(adult_EFF_with_data)
  adult_EFF_with_data <- adult_EFF_with_data+
    theme(legend.position = "none")

  EFF2_combined_with_data <- ggarrange(inf_EFF_with_data, inf_leg_data,
                                       adult_EFF_with_data, adult_leg_with_data,
                                       ncol = 2, nrow = 2, labels = c("A", "", "B", ""),
                                       font.label = list(size = 22),
                                       widths = c(1,0.5))+
    theme(legend.box = "vertical") +
    theme(plot.margin = margin(t = 10, unit = "mm"))
  ggsave(glue("figures/correlates_model_fit/Figure5_{use_ratio}.png"), height = 7, width = 12)
  ggsave(glue("figures/correlates_model_fit/Figure5_{use_ratio}.pdf"), height = 7, width = 12)
}

################################################################
