# Figure 2: binary logistic regression and sensitivity analyses for PAS scores.
source("00_common.R")
d <- factorial_data(read_data("PAS.csv", c("No", "Group", "Score")))
d$Score <- number(d$Score)
stopifnot(setequal(d$Score, c(2, 3)))
check_cells(d)
d <- d %>% mutate(Lower_score = as.integer(Score == 2),
                  CRS_c = ifelse(CRS == "CRS", .5, -.5),
                  TCS_c = ifelse(TCS == "TCS", .5, -.5),
                  CRS_TCS = CRS_c * TCS_c)
f <- Lower_score ~ CRS_c + TCS_c + CRS_TCS
m <- glm(f, data = d, family = binomial(link = "logit"))
a <- as.data.frame(car::Anova(m, type = 3, test.statistic = "LR"))
a$Term <- rownames(a)
save_csv(a, "PAS_logistic_LR.csv")
b <- coef(summary(m))
save_csv(data.frame(Term = rownames(b), beta = b[,1], OR = exp(b[,1]), SE = b[,2],
                    lower.CL = exp(b[,1] - qnorm(.975)*b[,2]),
                    upper.CL = exp(b[,1] + qnorm(.975)*b[,2])), "PAS_logistic_OR.csv")
# Penalized likelihood-ratio tests and profile penalized-likelihood intervals.
mf <- logistf::logistf(f, data = d, firth = TRUE, pl = TRUE)
save_csv(data.frame(Term = names(mf$coefficients), beta = mf$coefficients,
                    OR = exp(mf$coefficients), lower.CL = exp(mf$ci.lower),
                    upper.CL = exp(mf$ci.upper), p = mf$prob), "PAS_Firth.csv")
# Exact CMH main effects stratified by the other factor. OR > 1: increased
# odds of score 2 in the exposed condition.
score <- factor(d$Score, levels = c(2, 3))
cmh <- list(TCS = mantelhaen.test(table(score, factor(d$TCS, c("TCS", "Control")), d$CRS),
                                 exact = TRUE),
            CRS = mantelhaen.test(table(score, factor(d$CRS, c("CRS", "Non")), d$TCS),
                                 exact = TRUE))
save_csv(bind_rows(lapply(names(cmh), function(n) {
  x <- cmh[[n]]
  data.frame(Effect = n, OR = unname(x$estimate), lower.CL = x$conf.int[1],
             upper.CL = x$conf.int[2], p = x$p.value)
})), "PAS_exact_CMH.csv")
save_csv(d %>% group_by(Group) %>%
           summarise(n = n(), Score2_percent = 100 * mean(Lower_score), .groups = "drop"),
         "PAS_summary.csv")
save_session("PAS")
