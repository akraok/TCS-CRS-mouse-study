# Figures 1C-D, 2, 3, 5 and 7: factorial analyses and metabolite sensitivity.
source("00_common.R")

# Continuous outcomes: Type III ANOVA with sum-to-zero contrasts.
fit_outcome <- function(d, outcome, hc3 = FALSE) {
  check_cells(d)
  fit <- lm(Data ~ CRS * TCS, data = d)
  a <- anova3(fit, hc3) %>% mutate(Outcome = outcome, .before = 1)
  if (!hc3) {
    ss <- car::Anova(fit, type = 3)
    a$partial_eta2 <- ss[a$Effect, "Sum Sq"] /
      (ss[a$Effect, "Sum Sq"] + deviance(fit))
  }
  a
}
# Weekly food intake normalized to the average BW at the two interval endpoints.
bw <- read_bw()
chow <- factorial_data(read_data("Chow.csv", c("No", "Group", "Week", "Chow")))
chow$Week <- number(chow$Week); chow$Chow <- number(chow$Chow)
stopifnot(setequal(chow$Week, 3:6), all(chow$Chow >= 0))
check_cells(chow, "Week")
food <- chow %>%
  left_join(select(bw, No, Group, Week, BW_end = BW), by = c("No", "Group", "Week")) %>%
  left_join(transmute(bw, No, Group, Week = Week + 1, BW_start = BW),
            by = c("No", "Group", "Week")) %>%
  mutate(Daily = 1000 * Chow / (7 * (BW_start + BW_end)/2)) %>%
  group_by(No, Group, CRS, TCS) %>% summarise(Data = mean(Daily), .groups = "drop")
stopifnot(all(is.finite(food$Data)))
# 10 ppm = 10 mg/kg diet = 0.01 mg/g diet.
intake <- food %>% filter(TCS == "TCS") %>% mutate(TCS_intake = Data * 0.01)
test <- t.test(intake$TCS_intake[intake$CRS == "CRS"],
               intake$TCS_intake[intake$CRS == "Non"], var.equal = FALSE)
save_csv(data.frame(estimate = unname(test$estimate[1] - test$estimate[2]),
                    lower.CL = test$conf.int[1], upper.CL = test$conf.int[2],
                    p = test$p.value), "TCS_intake_Welch.csv")
save_csv(intake %>% group_by(Group) %>%
           summarise(mean = mean(TCS_intake), SEM = sd(TCS_intake)/sqrt(n()), .groups = "drop"),
         "TCS_intake_summary.csv")

sac <- factorial_data(read_data("Sac.csv", c("No", "Group", "Liver", "Colon_length")))
liver <- transform(sac, Data = number(Liver))
colon <- transform(sac, Data = number(Colon_length))
fitc <- factorial_data(read_data("FITC.csv", c("Group", "Data")))
fitc$Data <- number(fitc$Data)
outcomes <- list(Food_intake = food, Liver_weight = liver, Colon_length = colon,
                 FITC = fitc)
save_csv(bind_rows(lapply(names(outcomes), function(n) fit_outcome(outcomes[[n]], n))),
         "Physiological_ANOVA.csv")
save_csv(bind_rows(lapply(names(outcomes), function(n)
  anova_diagnostics(lm(Data ~ CRS * TCS, data = outcomes[[n]]), outcomes[[n]]) %>%
    mutate(Outcome = n))), "Physiological_diagnostics.csv")

# Colonic qPCR: log2 relative expression; BH separately across seven genes
# for each main effect and their interaction.
qp <- factorial_data(read_data("Colon_qPCR.csv", c("No", "Group", "Targets", "Data")))
qp$Data <- number(qp$Data)
genes <- c("Tnf", "Il1b", "Il6", "Tjp1", "Ocln", "Muc2", "Tff3")
stopifnot(setequal(qp$Targets, genes), all(qp$Data > 0))
check_cells(qp, "Targets")
qpa <- bind_rows(lapply(genes, function(g) {
  z <- filter(qp, Targets == g)
  z$Data <- log2(z$Data)
  fit_outcome(z, g)
})) %>% group_by(Effect) %>% mutate(q = p.adjust(p, "BH")) %>% ungroup()
save_csv(qpa, "Colon_qPCR_ANOVA.csv")

# Six SCFAs and six tryptophan-related metabolites: raw (primary) and
# log2, each conventional and HC3. Separate BH families by category/model/effect.
for (category in c("SCFA", "Indole")) {
  dat <- read_metabolites(category)
  analytes <- unique(dat$Analyte)
  # Total SCFA, if used, is a separate composite endpoint (not in the six-analyte BH family).
  if (category == "SCFA") {
    total <- dat %>% group_by(No, Group, CRS, TCS) %>%
      summarise(Data = sum(Data), .groups = "drop")
    save_csv(fit_outcome(total, "Total_SCFA"), "Total_SCFA_ANOVA.csv")
  }
  models <- expand.grid(Log2 = c(FALSE, TRUE), HC3 = c(FALSE, TRUE))
  a <- bind_rows(lapply(seq_len(nrow(models)), function(i) {
    bind_rows(lapply(analytes, function(g) {
      z <- filter(dat, Analyte == g)
      if (models$Log2[i]) z$Data <- log2(z$Data)
      fit_outcome(z, g, hc3 = models$HC3[i]) %>%
        mutate(Log2 = models$Log2[i], HC3 = models$HC3[i])
    }))
  })) %>% group_by(Log2, HC3, Effect) %>% mutate(q = p.adjust(p, "BH")) %>% ungroup()
  save_csv(a, paste0(category, "_ANOVA_sensitivity.csv"))
  # Report the raw-scale interaction estimate for each analyte.
  interaction <- bind_rows(lapply(analytes, function(g) {
    z <- filter(dat, Analyte == g)
    contrast_effects(lm(Data ~ CRS * TCS, data = z)) %>%
      filter(contrast == "CRS:TCS") %>% mutate(Analyte = g)
  })) %>% mutate(q = p.adjust(p.value, "BH"))
  save_csv(interaction, paste0(category, "_interaction_estimates.csv"))
  # Follow up significant primary interactions: joint Holm across all four
  # comparisons for all selected analytes (Indole: 3 x 4 in this study).
  selected <- a %>% filter(!Log2, !HC3, Effect == "CRS:TCS", q < .05) %>% pull(Outcome)
  if (length(selected)) {
    ce <- bind_rows(lapply(selected, function(g) {
      z <- filter(dat, Analyte == g)
      simple_effects(lm(Data ~ CRS * TCS, data = z)) %>% mutate(Analyte = g)
    })) %>% mutate(p_holm = p.adjust(p.value, "holm"))
    save_csv(ce, paste0(category, "_simple_effects.csv"))
  }
  save_csv(bind_rows(lapply(analytes, function(g) {
    z <- filter(dat, Analyte == g)
    anova_diagnostics(lm(Data ~ CRS * TCS, data = z), z) %>% mutate(Analyte = g)
  })), paste0(category, "_diagnostics.csv"))
}

# Ex vivo TCS formation: only active, substrate-containing animal extracts
# after 10 min are included in inference. Inactive and residual TCS-G descriptive.
conv <- read_conversion()
active <- conv %>% filter(Heat == "active") %>% mutate(Data = Formation)
fit <- lm(Data ~ CRS * TCS, data = active)
save_csv(bind_rows(fit_outcome(active, "TCS_formation") %>% mutate(Model = "Conventional"),
                   fit_outcome(active, "TCS_formation", TRUE) %>% mutate(Model = "HC3")),
         "Conversion_ANOVA.csv")
save_csv(bind_rows(contrast_effects(fit) %>% mutate(Model = "Conventional"),
                   contrast_effects(fit, vcov. = sandwich::vcovHC(fit, type = "HC3")) %>%
                     mutate(Model = "HC3")), "Conversion_effect_estimates.csv")
save_csv(as.data.frame(confint(emmeans(fit, ~ CRS * TCS), adjust = "none")),
         "Conversion_EMM.csv")
main_percent <- bind_rows(lapply(c("CRS", "TCS"), function(v) {
  means <- as.data.frame(emmeans(fit, specs = v, weights = "equal"))$emmean
  data.frame(Effect = v, Percent_change = 100 * (means[2]/means[1] - 1))
}))
save_csv(main_percent, "Conversion_main_effect_percent_change.csv")
save_csv(anova_diagnostics(fit, active), "Conversion_diagnostics.csv")
save_csv(conv %>% group_by(Group, Heat) %>%
           summarise(n = n(), TCS_mean = mean(Formation), TCS_SEM = sd(Formation)/sqrt(n),
                     TCSG_mean = mean(Residual_TCSG), TCSG_SEM = sd(Residual_TCSG)/sqrt(n),
                     .groups = "drop"), "Conversion_descriptive.csv")
save_session("Factorial")
