## 07_grade4_IDH_sensitivity.R
## Reviewer (konsulen) point: IDH status also affects survival in grade 4 glioma.
## Adds IDH status (TCGA pan-glioma subtype table, Ceccarelli 2016, via TCGAbiolinks)
## to the TCGA grade 4 cohort and repeats the HEATR3 Cox model.
## Same analysis set as Table 1 (n = 257, 217 deaths); same transform (log2(x + 1))
## and the same within-cohort standardization as script 05.

suppressPackageStartupMessages({
  library(data.table); library(survival); library(TCGAbiolinks)
})

BASE <- "D:/RESIDENSI/Thesis-PPDS/R"
OUT  <- file.path(BASE, "results_final"); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
## Same file, columns and preprocessing as script 05 (GitHub version)
CLIN <- file.path(BASE, "TCGA_GBM_merged.csv")
COL  <- c(id = "patient_id", OS_time = "OS_time", OS_event = "OS_event",
          age = "age_at_diagnosis", sex = "gender")
if (!file.exists(CLIN)) stop("File not found: ", CLIN)
LOG <- character(); note <- function(...) { s <- paste0(...); message(s); LOG <<- c(LOG, s) }
fhr <- function(h, l, u) sprintf("%.2f (%.2f-%.2f)", h, l, u)

## ---- 1. Load grade 4 data exactly as script 05 ----------------------------
d0 <- as.data.frame(fread(CLIN, check.names = FALSE))
miss <- setdiff(c(COL, "HEATR3"), names(d0))
if (length(miss)) stop("Columns not found: ", paste(miss, collapse = ", "))
d <- setNames(d0[, unname(COL)], names(COL))
x <- suppressWarnings(as.numeric(d0$HEATR3))
if (any(x < 0, na.rm = TRUE)) stop("Negative HEATR3 values")
d$HEATR3 <- log2(x + 1)                                        # transform = "log2p1"
d$patient <- substr(gsub("[.]", "-", toupper(trimws(d$id))), 1L, 12L)
if (anyDuplicated(d$patient)) stop("Duplicate patient IDs in ", CLIN)
d$OS_time  <- as.numeric(d$OS_time); d$OS_event <- as.numeric(d$OS_event)
d$age      <- as.numeric(d$age) / 365.25                       # age_unit = "days"
d$sex      <- factor(tolower(trimws(d$sex)), levels = c("female", "male"))
d <- d[is.finite(d$OS_time) & !is.na(d$OS_event), ]
note("Rows with OS: ", nrow(d))

## ---- 2. Standardize as script 05, then keep the adjusted-model set -------
ref <- d$HEATR3[is.finite(d$HEATR3)]
d <- d[is.finite(d$HEATR3), ]
d$H3 <- (d$HEATR3 - mean(ref)) / sd(ref)                       # SD over all with HEATR3, as script 05
d <- d[!is.na(d$age) & !is.na(d$sex), ]
note("Adjusted-model set: n = ", nrow(d), ", deaths = ", sum(d$OS_event),
     "  (Table 1: n = 257, deaths = 217)")

## ---- 3. IDH status from the pan-glioma subtype table ----------------------
sub <- as.data.frame(TCGAquery_subtype(tumor = "gbm"))
sub <- sub[!duplicated(sub$patient), c("patient", "IDH.status")]
d <- merge(d, sub, by = "patient", all.x = TRUE)
d$IDH <- factor(d$IDH.status, levels = c("WT", "Mutant"))
tab <- table(d$IDH, useNA = "ifany")
note("IDH in analysis set: ", paste(names(tab), tab, sep = " = ", collapse = "; "))
note("Deaths by IDH: ", paste(names(tapply(d$OS_event, d$IDH, sum)),
                              tapply(d$OS_event, d$IDH, sum), sep = " = ", collapse = "; "))

## ---- 4. Models -------------------------------------------------------------
fit_row <- function(label, f, data, term = "H3") {
  m <- coxph(f, data = data)
  s <- summary(m)$conf.int; p <- summary(m)$coefficients[term, "Pr(>|z|)"]
  ph <- tryCatch(cox.zph(m)$table["GLOBAL", "p"], error = function(e) NA)
  data.frame(model = label, n = m$n, deaths = m$nevent,
             HR = s[term, 1], lower = s[term, 3], upper = s[term, 4], p = p,
             HR_CI = fhr(s[term, 1], s[term, 3], s[term, 4]), PH_global_p = ph)
}
k <- d[!is.na(d$IDH), ]
R <- rbind(
  fit_row("A. All grade 4, age + sex (as Table 1)",            Surv(OS_time, OS_event) ~ H3 + age + sex, d),
  fit_row("B. Known IDH, age + sex (same patients as C-D)",    Surv(OS_time, OS_event) ~ H3 + age + sex, k),
  fit_row("C. Known IDH, age + sex + IDH (covariate)",         Surv(OS_time, OS_event) ~ H3 + age + sex + IDH, k),
  fit_row("D. Known IDH, age + sex, stratified by IDH",        Surv(OS_time, OS_event) ~ H3 + age + sex + strata(IDH), k),
  fit_row("E. IDH-wildtype only, age + sex",                   Surv(OS_time, OS_event) ~ H3 + age + sex, k[k$IDH == "WT", ])
)
## IDH effect itself in grade 4 (konsulen's point), and HEATR3 x IDH interaction
mi <- coxph(Surv(OS_time, OS_event) ~ H3 + age + sex + IDH, data = k)
si <- summary(mi)
note("IDH-mutant vs wildtype in grade 4 (adjusted for HEATR3, age, sex): HR ",
     fhr(si$conf.int["IDHMutant", 1], si$conf.int["IDHMutant", 3], si$conf.int["IDHMutant", 4]),
     ", p = ", signif(si$coefficients["IDHMutant", "Pr(>|z|)"], 3))
mx <- coxph(Surv(OS_time, OS_event) ~ H3 * IDH + age + sex, data = k)
note("HEATR3 x IDH interaction in grade 4: p = ",
     signif(summary(mx)$coefficients["H3:IDHMutant", "Pr(>|z|)"], 3),
     "  (only ", sum(k$IDH == "Mutant"), " IDH-mutant patients: interpret with caution)")

print(R[, c("model", "n", "deaths", "HR_CI", "p", "PH_global_p")], row.names = FALSE)
fwrite(R, file.path(OUT, "Grade4_HEATR3_IDH_sensitivity.csv"))
fwrite(d[, c("patient", "OS_time", "OS_event", "age", "sex", "HEATR3", "IDH")],
       file.path(OUT, "Grade4_analysis_set_with_IDH.csv"))
writeLines(c(LOG, "", capture.output(print(R[, c("model", "n", "deaths", "HR_CI", "p", "PH_global_p")],
                                            row.names = FALSE))),
           file.path(OUT, "SUMMARY_grade4_IDH.txt"))

## ---- 5. Columns available for the CNS5 reclassification (next step) -------
lgg_sub <- as.data.frame(TCGAquery_subtype(tumor = "lgg"))
cat("\nColumns in LGG subtype table (send these back):\n"); print(names(lgg_sub))
note("Done. Files in ", OUT)
