# some plotting things
theme_set(theme_bw(base_size = 17))

th <- theme(strip.background = element_rect(fill = NA),
            panel.border = element_blank(),
            axis.line = element_line(),
            legend.text=element_text(size=18, hjust = 0),
            legend.title=element_text(size=18),
            axis.text=element_text(size=18),
            axis.title=element_text(size=20),
            strip.text = element_text(size = 16))

drug_cols <- c("AstraZeneca and Sanofi" = "red3",
               "Nirsevimab" = "red3",
               "GSK" = "#FDC718FF",
               "Janssen" = "#3E938BFF",
               "MedImmune" = "#1D373AFF",
               "Moderna" = "#1942CDFF",
               "Pfizer" = "#73D8FEFF",
               "Bavarian Nordic" = "burlywood4",
               "Palivizumab" = "green4",
               "GSK-ChAd155-Child" = "pink",
               "ChAd155-RSV" = "pink",
               "RSV fusion (F) protein nanoparticle vaccine" = "purple",
               "Novavax" = "purple",
               "ResVax" = "purple",
               "Abrysvo" = "#73D8FEFF",
               "RSVpreF" = "#73D8FEFF",
               "Arexvy" = "#FDC718FF",
               "RSVPreF3-Mat" = "#FDC718FF",
               "RSVPreF3" = "#FDC718FF",
               "Clesrovimab" = "olivedrab",
               "Merck" = "olivedrab")

grey_col = "grey80"

extra_drug_cols <- c(
  "AstraZeneca and Sanofi" = grey_col,
  "GSK" = grey_col,
  "Janssen" = grey_col,
  "MedImmune" = grey_col,
  "Moderna" = grey_col,
  "Novavax" =grey_col,
  "Pfizer" = grey_col,
  "Bavarian Nordic" =grey_col,
  "GSK-ChAd155-Child" = grey_col,
  "ChAd155-RSV" = grey_col,
  "Nirsevimab"= grey_col,
  "RSV fusion (F) protein nanoparticle vaccine" = grey_col,
  "RSVpreF" = grey_col,
  "RSVPreF3" = grey_col,
  "Clesrovimab" = grey_col,
  "Merck" = grey_col,
               "Palivizumab" = "#ff00ff",
               "Assad et. al." = "#b8432f",
               "Moline et. al." = "#eb6363",
               "Estrella-Porter et. al." = "red1",
               "Ezpeleta et. al." = "#784339be",
               "López-Lacort et. al." = "#f27c46",
               "Buchwald et. al. (RSV-A)" = "dodgerblue1",
               "Buchwald et. al. (RSV-B)" = "skyblue",
               "Stensballe et. al." = "mediumpurple1",
               "Eick et. al." = "aquamarine2",
               "Piedra et. al. (RSV-A)" = "gold2",
               "Piedra et. al. (RSV-B)" = "gold4")

drug_cols_2 <- c("AstraZeneca and Sanofi Wilkins" = "red3",
                 "GSK Bebia" = "#FDC718FF",
                 "GSK Banooni" = "orange3",
                 "Janssen" = "#3E938BFF",
                 "MedImmune" = "#1D373AFF",
                 "Moderna" = "#1942CDFF",
                 "Novavax Muňoz" = "purple3",
                 "Novavax Madhi" = "plum3",
                 "Pfizer Simões" = "#73D8FEFF",
                 "Pfizer Munjal (Pfizer slides)" = "cyan2",
                 "Merck Zar" = "olivedrab")

plot_labels_1 <- c("AstraZeneca and Sanofi" = "AZ & Sanofi",
                   "GSK" = "GSK",
                   "Novavax" = "Novavax",
                   "Pfizer" = "Pfizer",
                   "IgG" = "IgG",
                   "neutralising" = "neutralising",
                   "AstraZeneca and Sanofi Nirsevimab" = "AZ & Sanofi, Nirsevimab",
                   "GSK RSVPreF3" = "GSK, RSVPreF3",
                   "Novavax RSV fusion (F) protein nanoparticle vaccine" = "Novavax, ResVax",
                   "Pfizer RSVpreF" = "Pfizer, RSVpreF",
                   "AstraZeneca and Sanofi Wilkins" = "AZ & Sanofi, Wilkins",
                   "GSK Bebia" = "GSK, Bebia",
                   "Novavax Madhi" = "Novavax, Madhi",
                   "Novavax Muňoz"= "Novavax, Muňoz",
                   "Pfizer Simões" = "Pfizer, Simões",
                   "GSK Banooni" = "GSK, Banooni",
                   "Merck Zar" = "Merck, Zar")

plot_labels_2 <- c("AstraZeneca and Sanofi" = "AZ & Sanofi, Nirsevimab",
                   "GSK" = "GSK, RSVPreF3",
                   "Novavax" = "Novavax, RSV fusion (F) protein nanoparticle vaccine ",
                   "Pfizer" = "Pfizer, RSVpreF",
                   "Bavarian Nordic" = "Bavarian Nordic, MVA-BN-RSV",
                   "Janssen" = "Janssen, Ad26.RSV.preF-RSV preF protein",
                   "MedImmune" = "MedImmune, MEDI7510",
                   "Moderna" = "Moderna, mRNA-1345",
                   "Merck"= "Merck, Clesrovimab")

drug_labels <- c("Nirsevimab" = "Nirsevimab",
                 "RSVPreF3" = "RSVPreF3-Mat",
                 "RSV fusion (F) protein nanoparticle vaccine" = "ResVax",
                 "RSVpreF" = "RSVpreF (Abrysvo)",
                 "Clesrovimab" = "Clesrovimab")

drug_labels_infants_2 <- c("AstraZeneca and Sanofi" = "Nirsevimab",
                           "GSK" = "RSVPreF3-Mat",
                           "Novavax" = "ResVax",
                           "Pfizer" = "Abrysvo",
                           "Palivizumab" = "Palivizumab",
                           "GSK-ChAd155-Child" = "ChAd155-RSV",
                           "Merck" = "Clesrovimab")

drug_labels_infants_extra = names(extra_drug_cols)[!(names(extra_drug_cols) %in% names(drug_labels_infants_2))]
names(drug_labels_infants_extra) = drug_labels_infants_extra
drug_labels_infants_2 = c(drug_labels_infants_2, drug_labels_infants_extra)


drug_labels_infants_3 <- c("ChAd155-RSV" = "ChAd155-RSV",
                           "Nirsevimab" = "Nirsevimab",
                           "RSV fusion (F) protein nanoparticle vaccine" = "ResVax",
                           "RSVpreF" = "Abrysvo",
                           "Palivizumab" = "Palivizumab",
                           "RSVPreF3" = "RSVPreF3-Mat",
                           "Celesrovimab" = "Clesrovimab")

drug_labels_adults_2 <- c("Bavarian Nordic" = "MVA-BN-RSV",
                          "GSK" = "Arexvy",
                          "Janssen" = "Ad26.RSV.preF-RSV preF protein",
                          "MedImmune" = "MEDI7510",
                          "Moderna" = "mRESVIA",
                          "Pfizer" = "Abrysvo",
                          "Individual Correlates (Ma et. al.)" = "Individual Correlates (Ma et. al.)")

col_adults <- c("#FDC718FF", "#3E938BFF", "#1D373AFF", "#1942CDFF", "#73D8FEFF")
col_adults_extra = rep(grey_col, length(col_adults)+1)

sev_names <- as_labeller(
  c("SYMPTOMATIC" = "symptomatic",
    "MODERATE" = "moderate",
    "SEVERE" = "severe",
    "HOSPITALISED" = "hospitalised"))

classification_names_with_data <- as_labeller(
  c("SYMPTOMATIC" = "symptomatic",
    "MODERATE" = "severe (nat. hist.)",
    "SEVERE" = "severe (extra data)",
    "HOSPITALISED" = "hospitalised"))

# Some specifics of the forest plot plotting theme
tm <- forest_theme(base_size = 12,
                   refline_col = "darkred",
                   arrow_type = "closed",
                   summary_fill = "#006400",
                   summary_col = "#006400")
