# Figure 6: TCS and TCS-G, Non-TCS vs CRS-TCS (five biological sample types).
source("00_common.R")
d <- read_tcs()
results <- d %>% group_by(Tissue, Compound) %>% group_modify(~{
  x <- .x$Data[.x$CRS == "Non"]
  y <- .x$Data[.x$CRS == "CRS"]
  t <- t.test(y, x, var.equal = FALSE)
  data.frame(n_Non = length(x), n_CRS = length(y), Mean_Non = mean(x), Mean_CRS = mean(y),
             SEM_Non = sd(x)/sqrt(length(x)), SEM_CRS = sd(y)/sqrt(length(y)),
             Difference = mean(y)-mean(x),
             Percent_change = 100*(mean(y)-mean(x))/mean(x),
             lower.CL = t$conf.int[1], upper.CL = t$conf.int[2],
             t = unname(t$statistic), df = unname(t$parameter), p = t$p.value)
}) %>% ungroup() %>% mutate(q = p.adjust(p, "BH"))
stopifnot(nrow(results) == 10L)
save_csv(results, "TCS_TCSG_Welch_BH.csv")
save_session("TCS")
