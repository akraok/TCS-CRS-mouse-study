# Shared input and statistical helpers. Run scripts from this directory.
library(dplyr)
library(tidyr)
library(emmeans)
options(contrasts = c("contr.sum", "contr.poly"))
data_dir <- Sys.getenv("TCS_DATA_DIR", "CSV")
results_dir <- Sys.getenv("TCS_RESULTS_DIR", "results")
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)
groups <- c("Non_Control", "Non_TCS", "CRS_Control", "CRS_TCS")
effects <- c("CRS", "TCS", "CRS:TCS")

read_data <- function(file, required) {
  path <- file.path(data_dir, file)
  d <- read.csv(path, check.names = FALSE, colClasses = "character",
                na.strings = c("", "NA", "NaN"), fileEncoding = "UTF-8-BOM")
  if (ncol(d) == 1L)
    d <- read.delim(path, check.names = FALSE, colClasses = "character",
                    na.strings = c("", "NA", "NaN"), fileEncoding = "UTF-8-BOM")
  names(d) <- trimws(names(d))
  d[] <- lapply(d, function(x) {x <- trimws(x); x[x == ""] <- NA_character_; x})
  if (!all(required %in% names(d)))
    stop(file, ": missing columns: ", paste(setdiff(required, names(d)), collapse = ", "))
  d
}
number <- function(x) {
  z <- suppressWarnings(as.numeric(x))
  if (any(!is.finite(z))) stop("Missing or nonnumeric measurement.")
  z
}
group_name <- function(x) gsub("-", "_", trimws(x), fixed = TRUE)
factorial_data <- function(d) {
  if ("No" %in% names(d)) {
    # The original animal IDs are integers; normalize leading zeros if present.
    ids <- suppressWarnings(as.integer(d$No))
    if (all(!is.na(ids)) && all(grepl("^[0-9]+$", d$No)))
      d$No <- as.character(ids)
  }
  d$Group <- factor(group_name(d$Group), levels = groups)
  if (anyNA(d$Group)) stop("Invalid group label.")
  d$CRS <- factor(ifelse(grepl("^CRS_", d$Group), "CRS", "Non"), c("Non", "CRS"))
  d$TCS <- factor(ifelse(grepl("_TCS$", d$Group), "TCS", "Control"), c("Control", "TCS"))
  d
}
check_cells <- function(d, keys = character(), exposed = FALSE) {
  lev <- if (exposed) groups[c(2, 4)] else groups
  if (!setequal(as.character(d$Group), lev)) stop("Unexpected groups.")
  n <- d %>% count(across(all_of(c(keys, "Group"))))
  if (nrow(n) != length(lev) * (if (length(keys)) nrow(unique(d[keys])) else 1L))
    stop("Missing group-by-outcome cells.")
  if (any(n$n != 8)) stop("Expected eight animals per group and outcome.")
  if ("No" %in% names(d)) {
    if (anyNA(d$No) || anyDuplicated(d[c("No", keys)])) stop("Invalid/duplicate mouse ID.")
    if (anyDuplicated(unique(d[c("No", "Group")])$No)) stop("Inconsistent group assignments.")
  }
  invisible(d)
}
save_csv <- function(x, file) write.csv(x, file.path(results_dir, file), row.names = FALSE)
save_session <- function(prefix) writeLines(capture.output(sessionInfo()),
                                            file.path(results_dir, paste0(prefix, "_sessionInfo.txt")))
anova3 <- function(fit, hc3 = FALSE) {
  a <- if (hc3) car::Anova(fit, type = 3, white.adjust = "hc3") else car::Anova(fit, type = 3)
  a <- as.data.frame(a)
  a$Effect <- rownames(a)
  rownames(a) <- NULL
  a %>% filter(Effect %in% effects) %>%
    transmute(Effect, F = .data[["F value"]], df1 = Df, df2 = df.residual(fit),
              p = .data[["Pr(>F)"]])
}
anova_diagnostics <- function(fit, d) {
  data.frame(Shapiro_p = shapiro.test(residuals(fit))$p.value,
             Levene_p = car::leveneTest(residuals(fit), d$Group, center = median)[1, "Pr(>F)"])
}
# Contrast signs: second group minus first, based on actual EMM grid order.
simple_methods <- function(e) {
  g <- with(as.data.frame(e), paste(CRS, TCS, sep = "_"))
  pair <- function(a, b) {
    stopifnot(sum(g == a) == 1L, sum(g == b) == 1L)
    as.numeric(g == b) - as.numeric(g == a)
  }
  list("Non-Control vs Non-TCS" = pair(groups[1], groups[2]),
       "CRS-Control vs CRS-TCS" = pair(groups[3], groups[4]),
       "Non-Control vs CRS-Control" = pair(groups[1], groups[3]),
       "Non-TCS vs CRS-TCS" = pair(groups[2], groups[4]))
}
simple_effects <- function(fit, ...) {
  e <- emmeans(fit, ~ CRS * TCS, ...)
  as.data.frame(summary(contrast(e, simple_methods(e), adjust = "none"),
                        infer = c(TRUE, TRUE), level = .95, adjust = "none"))
}
contrast_effects <- function(fit, ...) {
  e <- emmeans(fit, ~ CRS * TCS, ...)
  g <- as.data.frame(e)
  c <- ifelse(g$CRS == "CRS", 1, -1)
  t <- ifelse(g$TCS == "TCS", 1, -1)
  as.data.frame(summary(contrast(e, list(CRS = c/2, TCS = t/2, "CRS:TCS" = c*t),
                                adjust = "none"),
                        infer = c(TRUE, TRUE), level = .95, adjust = "none"))
}
read_bw <- function() {
  d <- factorial_data(read_data("BW.csv", c("No", "Group", "BW", "Week")))
  d$BW <- number(d$BW); d$Week <- number(d$Week)
  stopifnot(all(d$BW > 0), setequal(d$Week, 0:6))
  check_cells(d, "Week")
  d %>% mutate(Mouse = factor(No)) %>% arrange(Group, No, Week)
}
read_metabolites <- function(category) {
  d <- factorial_data(read_data(paste0(category, ".csv"), c("No", "Group", category, "Data")))
  d$Data <- number(d$Data)
  a <- toupper(d[[category]])
  allowed <- if (category == "SCFA") c("AA", "PA", "BA", "IBA", "VA", "IVA") else
    c("TRP", "KYN", "KA", "IAA", "ILA", "IPA")
  stopifnot(setequal(a, allowed), all(d$Data > 0))
  a[a == "TRP"] <- "Trp"; a[a == "KYN"] <- "Kyn"
  d$Analyte <- a
  check_cells(d, "Analyte")
  d
}
read_conversion <- function() {
  d <- read_data("Conversion.csv", c("No", "Group", "Time", "Heat", "TCS-G",
                                      "Data_TCS", "Data_TCS-G"))
  if (all(na.omit(group_name(d$No)) %in% groups)) {
    tmp <- d$No; d$No <- d$Group; d$Group <- tmp
  }
  d <- d %>% filter(suppressWarnings(as.numeric(Time)) == 10,
                    tolower(Heat) %in% c("active", "inactive"),
                    tolower(.data[["TCS-G"]]) == "yes",
                    !(is.na(No) & is.na(Group)))
  d <- factorial_data(d)
  d$Heat <- factor(tolower(d$Heat), levels = c("active", "inactive"))
  d$Formation <- number(d$Data_TCS)
  d$Residual_TCSG <- number(d[["Data_TCS-G"]])
  stopifnot(setequal(as.character(d$Heat), c("active", "inactive")))
  check_cells(d, "Heat")
  stopifnot(all(table(d$No, d$Heat) == 1), all(d$Formation >= 0), all(d$Residual_TCSG >= 0))
  d
}
read_tcs <- function() {
  d <- factorial_data(read_data("TCS.csv", c("No", "Group", "Tissue", "Compound", "Data")))
  z <- gsub("[^a-z]", "", tolower(d$Tissue))
  tissue <- c(cecal = "Cecal", cecalcontent = "Cecal", cecalcontents = "Cecal",
              colonal = "Colonic", colonic = "Colonic", coloniccontent = "Colonic",
              coloniccontents = "Colonic", fecal = "Fecal", feces = "Fecal",
              liver = "Liver", plasma = "Plasma")
  d$Tissue <- unname(tissue[z])
  z <- gsub("[^A-Z]", "", toupper(d$Compound))
  d$Compound <- ifelse(z == "TCS", "TCS",
                       ifelse(z %in% c("TCSG", "TCSGLUCURONIDE", "TRICLOSANGLUCURONIDE"), "TCSG", NA))
  d <- d %>% filter(TCS == "TCS") %>% droplevels()
  d$Data <- number(d$Data)
  stopifnot(!anyNA(d$Tissue), !anyNA(d$Compound), all(d$Data >= 0),
            length(unique(d$Tissue)) == 5, length(unique(d$Compound)) == 2)
  check_cells(d, c("Tissue", "Compound"), exposed = TRUE)
  d
}
