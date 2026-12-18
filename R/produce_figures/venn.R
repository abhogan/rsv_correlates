# Create Venn diagram

study_numbers_imm <- as.list(study_numbers_venn[,1:4])
study_numbers_imm <- lapply(study_numbers_imm, function(x) x[!is.na(x)])
fit_imm <- euler(study_numbers_imm)

p1 <- plot(fit_imm,
     quantities = list(cex=1.2),
     labels = list(labels = c("Infants &\nChildren", "Maternal", "General Adults", "Older Adults"), cex = 1.2),
     fill = c("#73a0b4", "#7abaa6", "#f2aa84", "#c680be"))

p1

study_numbers_eff <- as.list(study_numbers_venn[,5:6])
study_numbers_eff <- lapply(study_numbers_eff, function(x) x[!is.na(x)])
fit_eff <- euler(study_numbers_eff)
p2 <- plot(fit_eff,
           quantities = list(cex = 1.2),
           labels = list(labels = c("Efficacy &\nEffectiveness", "Immunogenicity"), cex = 1.2),
           fill = c("#66d0f6", "#bee396"))
p2
ggarrange(p1, p2, nrow= 1, labels = c("A","B"), font.label = list(size = 18 ), widths = c(1.3,1))

ggsave("figures/venn_diagram.png", height = 5, width = 10)
ggsave("Figure1.pdf", height = 5, width = 10)
