# Figure 1B and Supplementary Figure S1; sensitivity to residual variance.
source("00_common.R")
library(lmerTest)
library(nlme)
d <- read_bw() %>% group_by(No) %>%
  mutate(Relative_BW = 100 * BW / BW[Week == 0]) %>% ungroup()

# Equal-residual-variance models, REML and Type III Satterthwaite F-tests.
make_lmm <- function(d, response, rhs = "WeekF * CRS * TCS") {
  d$WeekF <- factor(d$Week)
  lmerTest::lmer(as.formula(paste(response, "~", rhs, "+ (1 | Mouse)")),
                 data = d, REML = TRUE)
}
diet <- d %>% filter(Week >= 2) %>% mutate(WeekF = factor(Week, levels = 2:6))
models <- list(
  BW_TCS_Week2to6 = make_lmm(diet, "BW"),
  BW_Week0to6 = make_lmm(d, "BW"),
  BW_CRS_Week0to2 = make_lmm(filter(d, Week <= 2), "BW", "WeekF * CRS"),
  BW_percent_Week1to6 = make_lmm(filter(d, Week >= 1), "Relative_BW"),
  BW_percent_TCS_Week2to6 = make_lmm(diet, "Relative_BW")
)
tests <- bind_rows(lapply(names(models), function(n) {
  a <- as.data.frame(anova(models[[n]], type = 3, ddf = "Satterthwaite"))
  a$Effect <- rownames(a); a$Model <- n; a
}))
save_csv(tests, "BW_LMM_ANOVA.csv")
# For each week extract cell means and four simple contrasts.
week_results <- function(fit, weeks) {
  means <- bind_rows(lapply(weeks, function(w) {
    e <- emmeans(fit, ~ CRS * TCS, at = list(WeekF = as.character(w)))
    as.data.frame(confint(e, level = .95, adjust = "none")) %>% mutate(Week = w)
  }))
  comparisons <- bind_rows(lapply(weeks, function(w) {
    simple_effects(fit, at = list(WeekF = as.character(w))) %>% mutate(Week = w)
  })) %>% group_by(Week) %>%
    mutate(p_holm_within_week = p.adjust(p.value, "holm")) %>%
    ungroup() %>% mutate(p_holm_all_weeks = p.adjust(p.value, "holm"))
  list(means = means, comparisons = comparisons)
}
for (n in setdiff(names(models), "BW_CRS_Week0to2")) {
  fit <- models[[n]]
  z <- week_results(fit, sort(unique(as.integer(as.character(model.frame(fit)$WeekF)))))
  save_csv(z$means, paste0(n, "_EMM.csv"))
  save_csv(z$comparisons, paste0(n, "_comparisons.csv"))
}
pre <- emmeans(models$BW_CRS_Week0to2, ~ CRS | WeekF)
pre <- as.data.frame(summary(contrast(pre, "revpairwise", adjust = "none"),
                            infer = c(TRUE, TRUE), adjust = "none"))
pre$p_holm_all_weeks <- p.adjust(pre$p.value, "holm")
save_csv(pre, "BW_CRS_preexposure_comparisons.csv")
save_csv(bind_rows(lapply(names(models), function(n) {
  m <- models[[n]]
  data.frame(Model = n, Shapiro_p = shapiro.test(residuals(m))$p.value,
             Singular = lme4::isSingular(m))
})), "BW_LMM_diagnostics.csv")

# Final reviewer sensitivity analysis: same fixed and random effects, group-specific
# residual variance. Compare ML fits; use REML for inference (nlme marginal F-tests).
diet <- diet %>% arrange(Mouse, Week)
homo_ml <- nlme::lme(BW ~ WeekF * CRS * TCS, random = ~1 | Mouse,
                     data = diet, method = "ML", na.action = na.fail)
hetero_ml <- update(homo_ml, weights = nlme::varIdent(form = ~1 | Group))
save_csv(as.data.frame(anova(homo_ml, hetero_ml)), "BW_variance_structure_comparison.csv")
homo <- update(homo_ml, method = "REML")
hetero <- update(hetero_ml, method = "REML")
save_csv(bind_rows(lapply(c("Homoscedastic", "Heteroscedastic"), function(n) {
  m <- if (n == "Homoscedastic") homo else hetero
  a <- as.data.frame(anova(m, type = "marginal"))
  a$Effect <- rownames(a); a$Model <- n; a
})), "BW_variance_model_ANOVA.csv")
z <- week_results(hetero, 2:6)
save_csv(z$means, "BW_heteroscedastic_EMM.csv")
save_csv(z$comparisons, "BW_heteroscedastic_planned_comparisons.csv")
r <- coef(hetero$modelStruct$varStruct, unconstrained = FALSE, allCoef = TRUE)
save_csv(data.frame(Group = names(r), Relative_residual_SD = as.numeric(r),
                    Relative_residual_variance = as.numeric(r)^2), "BW_residual_variance_ratios.csv")
save_csv(data.frame(diet, Fitted = fitted(hetero),
                    Normalized_residual = residuals(hetero, type = "normalized")),
         "BW_heteroscedastic_diagnostics.csv")
save_session("BW")
