###########################################################
# create plots with model 2 (infants) and model 1 (adults)
dat_palivizumab = data.frame(
  Classification = "SEVERE",
  log10Ab = 9,
  log10Ab_lower = 6.5,
  log10Ab_upper = 12.6,
  Eff = 0.56,
  Eff_lower = 0.36,
  Eff_upper = 0.70,
  Pharma = "Palivizumab",
  Drug = "Palivizumab"
) %>%
  mutate(Classification = factor(Classification, levels = c("SYMPTOMATIC", "MODERATE", "SEVERE")))

# dat_cc = data.frame(
#   Classification = "SEVERE",
#   # just get the nirsevimab abs
#   log10Ab = 10^filter(layer_data(inf_EFF, 2), colour == drug_cols["AstraZeneca and Sanofi"])$x[1],
#   log10Ab_lower = 10^filter(layer_data(inf_EFF, 1), colour == drug_cols["AstraZeneca and Sanofi"])$xmin[1],
#   log10Ab_upper = 10^filter(layer_data(inf_EFF, 1), colour == drug_cols["AstraZeneca and Sanofi"])$xmax[1],
#   Eff = c(0.83,.90,.74, .887,.844),
#   Eff_lower = c(0.734,.75,.65,.696,.768),
#   Eff_upper = c(0.892,.96,.8,.958,.9),
#   Pharma = c("Assad et. al.","Moline et. al.", "Estrella-Porter et. al.", "Ezpeleta et. al.","López-Lacort et. al."),
#   Drug = c("Assad et. al.","Moline et. al.","Estrella-Porter et. al.", "Ezpeleta et. al.", "López-Lacort et. al.")
# ) %>%
#   mutate(Classification = factor(Classification, levels = c("SYMPTOMATIC", "MODERATE", "SEVERE")))

dat_infants_infection = data.frame(Classification = "SYMPTOMATIC", log10Ab = log10(c(1:maxab)), Pharma = "Buchwald et. al. (RSV-A)", mid=1.84,low=1.09,high=3.1) %>%
  bind_rows( data.frame(Classification = "SYMPTOMATIC", log10Ab = log10(c(1:maxab)), Pharma = "Buchwald et. al. (RSV-B)", mid=1.41,low=1,high=2.3) ) %>%
  mutate(Eff_lower = 1-(1/low)^log10Ab,
         Eff_upper = 1-(1/high)^log10Ab,
         Eff = 1-(1/mid)^log10Ab ) %>%
  mutate(Classification = factor(Classification, levels = c("SYMPTOMATIC", "MODERATE", "SEVERE")))

dat_infants_hospitalisation = data.frame(Classification = "MODERATE", Pharma = "Stensballe et. al.", log10Ab = log10(c(1:maxab)), mid=.74,low=.62,high=.87) %>%
  rbind( data.frame(Classification = "MODERATE", Pharma = "Eick et. al.", log10Ab = log10(c(1:maxab)), mid=.69,low=.69,high=.69) ) %>%
  mutate(Eff = 1-(mid^log(10,2))^log10Ab,
         Eff_lower = 1-(high^log(10,2))^log10Ab,
         Eff_upper = 1-(low^log(10,2))^log10Ab) %>%
  bind_rows(
    data.frame(Classification = "MODERATE", Pharma = "Piedra et. al. (RSV-A)", log10Ab = log10(c(1:maxab)), mid=1.22,low=1.03,high=1.45) %>%
      rbind( data.frame(Classification = "MODERATE", Pharma = "Piedra et. al. (RSV-B)", log10Ab = log10(c(1:maxab)), mid=1.25,low=1.06,high=1.48)) %>%
      mutate(Eff = 1-((2-mid)^log(10,2))^log10Ab,
             Eff_lower = 1-((2-low)^log(10,2))^log10Ab,
             Eff_upper = 1-((2-high)^log(10,2))^log10Ab)
  ) %>%
  mutate(Classification = factor(Classification, levels = c("SYMPTOMATIC", "MODERATE", "SEVERE")))


dat_adults_correlates = data.frame(Classification_3 = "1 symptom", log10Ab = log10(c(1:maxab)), ma_eff = .539, ma_ab = .8260739, midA=.44,lowA=.3,highA=.65,midB=.42,lowB=.25,highB=.72) %>%
  bind_rows(data.frame(Classification_3 = "2 symptoms", log10Ab = log10(c(1:maxab)), ma_eff = .633, ma_ab = .8260739, midA=.44,lowA=.3,highA=.65,midB=.42,lowB=.25,highB=.72))%>%
  bind_rows(data.frame(Classification_3 = "3 symptoms", log10Ab = log10(c(1:maxab)), ma_eff = .629, ma_ab = .8260739, midA=.44,lowA=.3,highA=.65,midB=.42,lowB=.25,highB=.72))%>%
  mutate(
    EffA = 1-(1-ma_eff)*(1-midA)^(log10Ab-ma_ab),
    EffA_upper = 1-(1-ma_eff)*(1-lowA)^(log10Ab-ma_ab),
    EffA_lower = 1-(1-ma_eff)*(1-highA)^(log10Ab-ma_ab),
    EffB = 1-(1-ma_eff)*(1-midB)^(log10Ab-ma_ab),
    EffB_upper = 1-(1-ma_eff)*(1-lowB)^(log10Ab-ma_ab),
    EffB_lower = 1-(1-ma_eff)*(1-highB)^(log10Ab-ma_ab),
    Pharma = "Individual Correlates (Ma et. al.)",
    Classification_3 = factor(Classification_3, levels = c("1 symptom", "2 symptoms", "3 symptoms")),
    Classification = Classification_3)

