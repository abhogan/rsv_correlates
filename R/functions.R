#######################################
### Helper functions
#######################################

# converts RR to Efficacy
conv_sev <- function(x){
  p <- round((1-exp(x))*100,1)
  return(p)
}

# jitter function for adult correlates plot
jitter_function <- function(){
  myjit <- ggproto("fixJitter", PositionDodge,
                   width = 0.3,
                   dodge.width = 0.1,
                   jit = NULL,
                   compute_panel =  function (self, data, params, scales)
                   {#Generate Jitter if not yet
                     if(is.null(self$jit) ) {
                       self$jit <-jitter(rep(0, nrow(data)), amount=self$dodge.width)
                     }

                     data <- ggproto_parent(PositionDodge, self)$compute_panel(data, params, scales)

                     data$x <- data$x + self$jit
                     #For proper error extensions
                     if("xmin" %in% colnames(data)) data$xmin <- data$xmin + self$jit
                     if("xmax" %in% colnames(data)) data$xmax <- data$xmax + self$jit
                     data
                   } )
  return(myjit)
}

# function to add rows in the forest plot dataframe
add_group_rows <- function(data) {
  # Create rows to insert (adjust columns as needed)
  Drug = unique(data$Drug)
  before_row <- tibble(First_author_year = "Insert severity here", Drug = Drug)
  after_row = NULL
  #after_row <- tibble(First_author_year = "Insert pooled result here")
  # Combine the new rows with the original group data
  x <- bind_rows(before_row, data, after_row)
  return(x)
}

# function to add rows in the forest plot dataframe - also with heterogeneity row
add_group_rows_het <- function(data) {
  # Create rows to insert (adjust columns as needed)
  Drug = unique(data$Drug)
  before_row <- tibble(First_author_year = "Insert severity here", Drug = Drug)
  after_row = NULL
  after_row2 <- tibble(First_author_year = "XHeterogeneity", Drug = Drug)
  #after_row <- tibble(First_author_year = "Insert pooled result here")
  # Combine the new rows with the original group data
  x <- bind_rows(before_row, data, after_row, after_row2)
  return(x)
}

# function to add rows in the forest plot dataframe
add_group_rows_efficacy <- function(data) {
  # Create rows to insert (adjust columns as needed)
  before_row <- tibble(First_author_year = "Insert severity here")
  after_row = NULL
  # Combine the new rows with the original group data
  x <- bind_rows(before_row, data, after_row)
  return(x)
}

# function to add rows in the forest plot dataframe
add_group_rows_efficacy_het <- function(data) {
  # Create rows to insert (adjust columns as needed)
  before_row <- tibble(First_author_year = "Insert severity here")
  after_row = NULL
  after_row2 <- tibble(First_author_year = "XHeterogeneity")
  # Combine the new rows with the original group data
  x <- bind_rows(before_row, data, after_row, after_row2)
  return(x)
}



fun.var.within <- function(hessians) {
  Reduce('+', lapply(hessians, function(x) {
    solve(x)[ncol(x) - c((length(LowerB_all_models[[which(names(LowerB_all_models) ==
                                                            use_efficacy_model)]]) - 1):0), ncol(x) - c((length(LowerB_all_models[[which(names(LowerB_all_models) ==
                                                                                                                                           use_efficacy_model)]]) - 1):0)]
  })) / (length(hessians))
}

fun.var.between <- function(param_best) {
  Reduce('+', lapply(as.list(c(
    1:nrow(param_best)
  )), function(x) {
    as.matrix(param_best[x, ] - colMeans(param_best), ncol = 1) %*% t(as.matrix(param_best[x, ] -
                                                                                  colMeans(param_best)))
  })) / (nrow(param_best) - 1)
}

# transform log odds ratio back to efficacy
mytransf <- function(x)
{(1-exp(x) ) * 100}

# calculate I^2 for rma.mv models with level 2 sigma set to 0:
# formula based on: https://www.metafor-project.org/doku.php/tips:i2_multilevel_multivariate
# general_equation_for_boldsymbol_i_2
calc.i2 <- function(model){
  X <- model.matrix(model)
  W <- diag(1/model$vi)
  P <- W - W %*% X %*% solve(t(X) %*% W %*% X) %*% t(X) %*% W
  i2 <- 100 * model$sigma2[1] / (model$sigma2[1] + (model$k-model$p)/sum(diag(P))) # equation if level 2 (within study) is set to 0 (used here)
  # i2 <- 100 * model$sigma2 / (model$sigma2 + (model$k-model$p)/sum(diag(P))) # general equation
  i2.low <- 100 * confint(model)[[1]][1,2] / (confint(model)[[1]][1,2] + (model$k-model$p)/sum(diag(P)))
  i2.upp <- 100 * confint(model)[[1]][1,3] / (confint(model)[[1]][1,3] + (model$k-model$p)/sum(diag(P)))
  as.data.frame(cbind(i2,i2.low,i2.upp))
}

#######################################
### Helper functions
#######################################

# transform antibody datasets to log10 scale
transform_to_log10 <- function(dat){
  # transform all data to log10 scale
  dat$value_log10 <- 0
  dat$placebo_value_log10 <- 0
  dat$placebo_value_t0_log10 <- 0

  dat$value_log10[dat$Scale == "linear"] <- log10(dat$Value[dat$Scale == "linear"])
  dat$value_log10[dat$Scale == "log2"] <- (dat$Value[dat$Scale == "log2"]) / log(10, base = 2)
  dat$value_log10[dat$Scale == "log10"] <- dat$Value[dat$Scale == "log10"]

  dat$placebo_value_log10[dat$Scale == "linear"] <- log10(dat$Placebo_value[dat$Scale == "linear"])
  dat$placebo_value_log10[dat$Scale == "log2"] <- (dat$Placebo_value[dat$Scale == "log2"]) / log(10, base = 2)
  dat$placebo_value_log10[dat$Scale == "log10"] <- dat$Placebo_value[dat$Scale == "log10"]

  dat$placebo_value_t0_log10[dat$Scale == "linear"] <- log10(dat$Placebo_value_t0[dat$Scale == "linear"])
  dat$placebo_value_t0_log10[dat$Scale == "log2"] <- (dat$Placebo_value_t0[dat$Scale == "log2"]) / log(10, base = 2)
  dat$placebo_value_t0_log10[dat$Scale == "log10"] <- dat$Placebo_value_t0[dat$Scale == "log10"]

# Upper and lower bounds to log10 scale
  dat$Value_upper[dat$Scale == "log2"] <- (dat$Value_upper[dat$Scale == "log2"])/ log(10, base = 2)
  #dat$Value_upper[dat$Scale == "log10"] <- 10^(dat$Value_upper[dat$Scale == "log10"])
  dat$Value_upper[dat$Scale == "linear"] <- log10(dat$Value_upper[dat$Scale == "linear"])

  dat$Value_lower[dat$Scale == "log2"] <- (dat$Value_lower[dat$Scale == "log2"])/ log(10, base = 2)
  #dat$Value_lower[dat$Scale == "log10"] <- 10^(dat$Value_lower[dat$Scale == "log10"])
  dat$Value_lower[dat$Scale == "linear"] <- log10(dat$Value_lower[dat$Scale == "linear"])

  return(dat)
}

###############################################################
### PLOTTING FUNCTIONS ###
###############################################################

# plotting function for relative risk - infants and children
create_RR_plot <- function(data, preds){
  maxab <- max(data$log10Ab)
  minab <- min(data$log10Ab)

  plot <- ggplot() +
    geom_errorbarh(data = data, aes(y = RR, xmin = Ab_lower, xmax = Ab_upper, col = Drug), height = 0.05) +
    geom_errorbar(data = data, aes(x = 10^log10Ab, ymax = exp(RR_upper), ymin = exp(RR_lower), col = Drug), width = 0.1) +
    geom_line(data = filter(preds, log10Ab < maxab, log10Ab >minab), aes(x = 10^log10Ab, y = exp(pred)), size = 1) +
    geom_line(data = filter(preds, log10Ab > maxab | log10Ab < minab), aes(x = 10^log10Ab, y = exp(pred)), size = 1, linetype = "dotted") +
    geom_ribbon(data = preds, aes(x = 10^log10Ab, ymin = exp(ci.lb), ymax = exp(ci.ub)), fill="grey", size = .1, alpha = .4) +
    geom_point(data = data, aes(x = 10^log10Ab, y = RR, col = Drug), size = 5, shape = 18) +
    facet_grid(~Classification, labeller = sev_names) +
    labs(x = "antibody fold-rise", y = "relative risk", col = "product") +
    th +
    scale_x_log10(breaks = c(0,0.01,0.1,1,10, 100, 10000, 100000), limits = c(1,10^2.7)) +
    theme(strip.text.x = element_text(size = 18),
          axis.text=element_text(size=16)) +
    scale_color_manual(values = drug_cols, labels = drug_labels_infants_3) +
    scale_y_continuous(trans = "log",labels = label_number(accuracy = 0.01), breaks = c(0.01,0.03, 0.1, 0.3, 1, 3))
  return(plot)
}

# plotting function for efficacy in infants and children
create_eff_plot <- function(data, preds){

  maxab <- max(data$log10Ab)
  minab <- min(data$log10Ab)

  plot <- ggplot() +
    geom_errorbarh(data = data, aes(y = 1-RR, xmin = Ab_lower, xmax = Ab_upper, col = Drug), height = 0.05) +
    geom_errorbar(data = data, aes(x = 10^log10Ab, ymax = 1-exp(RR_upper), ymin = 1-exp(RR_lower), col = Drug), width = 0.1) +
    # geom_line(data = preds, aes(x = 10^log10Ab, y = 1-exp(pred)), size = 1) +

    geom_line(data = filter(preds, log10Ab < maxab, log10Ab >minab), aes(x = 10^log10Ab, y = 1-exp(pred)), size = 1) +
    geom_line(data = filter(preds, log10Ab > maxab), aes(x = 10^log10Ab, y = 1-exp(pred)), size = 1, linetype = "dotted") +
    geom_line(data = filter(preds, log10Ab < minab), aes(x = 10^log10Ab, y = 1-exp(pred)), size = 1, linetype = "dotted") +
    geom_ribbon(data = preds, aes(x = 10^log10Ab, ymin = 1-exp(ci.lb), ymax = 1-exp(ci.ub)), fill="grey", size = .1, alpha = .4) +
    geom_point(data = data, aes(x = 10^log10Ab, y = 1-RR, col = Drug), size = 5, shape = 18) +
    facet_grid(~Classification, labeller = sev_names) +
    labs(x = "antibody fold-rise", y = "efficacy", col = "product") +
    th +
    theme(strip.text.x = element_text(size = 18),
          axis.text=element_text(size=16),
          legend.text = element_text(size = 14)) +
    scale_color_manual(values = drug_cols, labels = drug_labels_infants_3)+
    scale_x_log10(breaks = c(0,0.01,0.1,1,10, 100, 10000, 100000), limits = c(0.8,10^2.7)) +
    scale_y_continuous(labels = percent, breaks = c(0, 0.25, 0.5, 0.75, 1)) +
    coord_cartesian(ylim = c(-0.1, 1.1))
  return(plot)
}

# plotting function for RR: ADULTS
create_RR_plot_adults <- function(data, preds){

  maxab <- max(data$rel_value)
  minab <- min(data$rel_value)

  plot <- ggplot() +
    geom_errorbarh(data = data, aes(y = RR, xmin = Ab_lower, xmax = Ab_upper, col = Pharma), height = 0.05) +
    geom_errorbar(data = data, aes(x = rel_value, ymax = exp(RR_upper), ymin = exp(RR_lower), col = Pharma), width = 0.1) +
   #geom_line(data = preds, aes(x = 10^log10Ab, y = exp(pred)), size = 1) +

    geom_line(data = filter(preds, rel_value < maxab, rel_value >minab), aes(x = rel_value, y = exp(pred)), size = 1) +

    geom_line(data = filter(preds, rel_value > maxab ), aes(x = rel_value, y = exp(pred)), size = 1, linetype = "dotted") +

    geom_line(data = filter(preds,rel_value < minab), aes(x = rel_value, y = exp(pred)), size = 1, linetype = "dotted") +

    geom_ribbon(data = preds, aes(x = rel_value, ymin = exp(ci.lb), ymax = exp(ci.ub)), fill="grey", size = .1, alpha = .4) +
    geom_point(data = data, aes(x = rel_value, y = RR, col = Pharma), size = 5, shape = 18) +
    facet_grid(~Classification) +
    labs(x = "antibody fold-rise", y = "relative risk", col = "product") +
    th +
    theme(strip.text.x = element_text(size = 18),
          axis.text=element_text(size=16)) +
    scale_x_log10(breaks = c(0,0.01,0.1,1,10, 100, 10000, 100000), limits = c(1,10^2.7)) +
    scale_color_manual(values = drug_cols, labels = drug_labels_adults_2) +
    scale_y_continuous(trans = "log",labels = label_number(accuracy = 0.01), breaks = c(0.01,0.03, 0.1, 0.3, 1, 3))
  plot
  return(plot)
}

# plotting function for efficacy: ADULTS
create_eff_plot_adults <- function(data, preds){

  maxab <- max(data$rel_value)
  minab <- min(data$rel_value)

    plot <- ggplot() +
    geom_errorbarh(data = data, aes(y = 1-RR, xmin = Ab_lower, xmax = Ab_upper, col = Pharma), height = 0.05) +
    geom_errorbar(data = data, aes(x = 10^log10Ab, ymax = 1-exp(RR_upper), ymin = 1-exp(RR_lower), col = Pharma), width = 0.1) +
    # geom_line(data = preds, aes(x = 10^log10Ab, y = 1-exp(pred)), size = 1) +
      geom_line(data = filter(preds, rel_value < maxab, rel_value >minab), aes(x = rel_value, y = 1-exp(pred)), size = 1) +
      geom_line(data = filter(preds, rel_value > maxab ), aes(x = rel_value, y = 1-exp(pred)), size = 1, linetype = "dotted") +
      geom_line(data = filter(preds, rel_value < minab), aes(x = rel_value, y = 1-exp(pred)), size = 1, linetype = "dotted") +

    geom_ribbon(data = preds, aes(x = rel_value, ymin = 1-exp(ci.lb), ymax = 1-exp(ci.ub)), fill="grey", size = .1, alpha = .4) +
    geom_point(data = data, aes(x = rel_value, y = 1-RR, col = Pharma), size = 5, shape = 18) +
    facet_grid(~Classification) +
    labs(x = "antibody fold-rise", y = "efficacy", col = "product") +
    th +
    theme(strip.text.x = element_text(size = 18),
          axis.text=element_text(size=16)) +
    scale_color_manual(values = drug_cols, labels = drug_labels_adults_2)+
    scale_x_log10(breaks = c(0,0.01,0.1,1,10, 100, 10000, 100000), limits = c(1,10^2.7)) +
    scale_y_continuous(labels = percent, breaks = c(0, 0.25, 0.5, 0.75, 1)) +
    coord_cartesian(ylim = c(-0.1, 1.1))
  return(plot)
}

# plotting function for plotting merged titre-efficacy by classification
plot_data_classification <- function(data){
  p <- ggplot(data = data, aes(x = 10^rel_value, y = Efficacy*100, col = Pharma) )+
    geom_point(size = 5, shape = 18) +
    facet_grid(~Classification, labeller = sev_names) +
    geom_errorbar(aes(ymax = Eff_lower*100, ymin = Eff_upper*100)) +
    geom_errorbarh(aes(xmin = 10^Ab_lower, xmax = 10^Ab_upper)) +
    th +
    theme(legend.position = "right") +
    labs(x = "antibody fold-rise", y = "efficacy (%)", col = "product") +
    lims(y =c(-30, 100)) +
    scale_color_manual(values = drug_cols, labels = plot_labels_1) +
    scale_x_log10(breaks = c(0,0.01,0.1,1,10, 100, 10000, 100000), limits = c(1,500)) +
    scale_y_continuous(expand = expansion(add = c(10,10)))
  return(p)
}

# plotting function for plotting merged titre-OR by classification
plot_data_classification_OR <- function(data){
  p <- ggplot(data = data, aes(x = 10^rel_value, y = OR, col = Name) )+
    geom_point(size = 5, shape = 18) +
    facet_grid(~Classification, labeller = sev_names) +
    geom_errorbar(aes(ymax = exp(OR_lower), ymin = exp(OR_upper))) +
    geom_errorbarh(aes(xmin = 10^(Ab_lower), xmax = 10^Ab_upper)) +
    th +
    theme(legend.position = "right") +
    labs(x = "antibody fold-rise", y = "odds ratio", col = "product, study") +
    scale_x_log10(breaks = c(0,0.01,0.1,1,10, 100, 10000, 100000), limits = c(1,500)) +
    scale_color_manual(values = drug_cols_2, labels = plot_labels_1)
  return(p)
}

# add spearman values to plots
add_spearman_values <- function(p, data, use_ratio= "RR", population = "infants"){

  spearman_data = data %>%
    as.data.frame() %>%
    mutate(x = if(use_ratio =="OR") OR else RR,
           y = if(population=="infants") log10Ab else log10Ab,
           class = if(population=="infants") Classification else Classification_3,
    ) %>%
    select(any_of(c("x","y","class","Classification","Classification_3"))) %>%
    group_by(class) %>%
    summarise(p = cor.test(x,-y, method = "spearman")$p.value,
              rho = cor.test(x,-y, method = "spearman")$estimate,
              n = n()) %>%
    mutate(label = glue("\u03C1={signif(rho,2)}, p={signif(p,2)}\n(n={n})"))
    #mutate(label = glue(
    #"\u03C1={signif(rho, 2)} [{signif(rho_lower, 2)}, {signif(rho_upper, 2)}], p={signif(p, 2)}\n(n={n})"
print(spearman_data)

  # spearman_data = data %>%
  #   as.data.frame() %>%
  #   mutate(x = if(use_ratio =="OR") OR else RR,
  #          y = if(population=="infants") log10Ab else log10Ab,
  #          class = if(population=="infants") Classification else Classification_3,
  #   ) %>%
  #   select(any_of(c("x","y","class","Classification","Classification_3"))) %>%
  #   group_by(class) %>%
  #   summarise(p = correlation(data.frame(x,-y), method = "spearman")$p,
  #             rho = correlation(data.frame(x,-y), method = "spearman")$rho,
  #             n = n(),
  #             rho_lower = correlation(data.frame(x,-y), method = "spearman")$CI_low,
  #             rho_upper = correlation(data.frame(x,-y), method = "spearman")$CI_high) %>%
  #   #mutate(label = glue("\u03C1={signif(rho,2)}, p={signif(p,2)}\n(n={n})"))
  # mutate(label = glue(
  # "\u03C1={signif(rho, 2)} [{signif(rho_lower, 2)}, {signif(rho_upper, 2)}], p={signif(p, 2)}\n(n={n})"))
  # print(spearman_data)


  if(population=="infants") {
    spearman_data = rename(spearman_data, Classification = class)
  } else {
    spearman_data = rename(spearman_data, Classification = class)
  }
  p = p+geom_text(data = spearman_data, mapping=aes(label=label),x=2.3,y=0.15,hjust=1,vjust=1, size=4.5)
}

