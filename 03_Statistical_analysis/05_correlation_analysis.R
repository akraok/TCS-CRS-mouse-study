# Exploratory associations: unadjusted Spearman and adjusted HC3 regression.
source("00_common.R")

# Join individual mouse measurements, preserving the 32-mouse cohort.
c <- read_conversion() %>% filter(Heat == "active") %>% select(No, Group, CRS, TCS, Conversion = Formation)
s <- read_metabolites("SCFA") %>% select(No, Group, Analyte, Data) %>%
  pivot_wider(names_from = Analyte, values_from = Data, names_prefix = "SCFA_")
i <- read_metabolites("Indole") %>% select(No, Group, Analyte, Data) %>%
  pivot_wider(names_from = Analyte, values_from = Data, names_prefix = "Indole_")
t <- read_tcs() %>% filter(Tissue %in% c("Colonic", "Cecal")) %>%
  mutate(Variable = paste(Tissue, Compound, sep = "_")) %>%
  select(No, Group, Variable, Data) %>% pivot_wider(names_from = Variable, values_from = Data)
d <- c %>% left_join(s, by = c("No", "Group")) %>% left_join(i, by = c("No", "Group")) %>%
  left_join(t, by = c("No", "Group")) %>%
  mutate(CRS_c = ifelse(CRS == "CRS", .5, -.5),
         TCS_exposure = ifelse(TCS == "TCS", .5, -.5), CRS_TCS = CRS_c*TCS_exposure)
scfa <- paste0("SCFA_", c("AA", "BA", "IBA", "IVA", "PA", "VA"))
indole <- paste0("Indole_", c("IAA", "ILA", "IPA", "KA", "Trp", "Kyn"))
intestinal <- c("Colonic_TCSG", "Cecal_TCSG", "Colonic_TCS", "Cecal_TCS")
stopifnot(nrow(d) == 32, sum(d$TCS == "TCS") == 16,
          all(is.finite(as.matrix(d[c(scfa, indole, "Conversion")]))),
          all(is.finite(as.matrix(d[d$TCS == "TCS", intestinal]))))
plan <- bind_rows(
  data.frame(Family = "Conversion_TCS_TCSG", Outcome = intestinal, Predictor = "Conversion", TCS_only = TRUE),
  data.frame(Family = "Conversion_SCFA", Outcome = "Conversion", Predictor = scfa, TCS_only = FALSE),
  data.frame(Family = "Conversion_Indole", Outcome = "Conversion", Predictor = indole, TCS_only = FALSE),
  data.frame(Family = "Colonic_TCSG_SCFA", Outcome = "Colonic_TCSG", Predictor = scfa, TCS_only = TRUE),
  data.frame(Family = "Colonic_TCSG_Indole", Outcome = "Colonic_TCSG", Predictor = indole, TCS_only = TRUE)
)
analyse <- function(k) {
  p <- plan[k, ]
  z <- if (p$TCS_only) filter(d, TCS == "TCS") else d
  covariates <- if (p$TCS_only) "CRS_c" else c("CRS_c", "TCS_exposure", "CRS_TCS")
  x <- z[[p$Predictor]]; y <- z[[p$Outcome]]
  stopifnot(sd(x) > 0, sd(y) > 0)
  sp <- cor.test(x, y, method = "spearman", exact = FALSE)
  z$X <- as.numeric(scale(x)); z$Y <- as.numeric(scale(y))
  f <- lm(reformulate(c("X", covariates), response = "Y"), data = z)
  rob <- lmtest::coeftest(f, vcov. = sandwich::vcovHC(f, type = "HC3"),
                          df = df.residual(f))
  beta <- rob["X",1]; se <- rob["X",2]; crit <- qt(.975, df.residual(f))
  data.frame(p, n = nrow(z), Spearman_rho = unname(sp$estimate), Spearman_p = sp$p.value,
             HC3_beta = beta, HC3_SE = se, lower.CL = beta-crit*se,
             upper.CL = beta+crit*se, HC3_p = rob["X",4])
}
res <- bind_rows(lapply(seq_len(nrow(plan)), analyse)) %>%
  group_by(Family) %>% mutate(HC3_q = p.adjust(HC3_p, "BH")) %>%
  ungroup() %>% mutate(HC3_q_global = p.adjust(HC3_p, "BH"))
stopifnot(nrow(res) == 28L)
save_csv(res, "Correlation_HC3.csv")
save_session("Correlation")
