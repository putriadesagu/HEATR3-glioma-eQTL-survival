## 09_CNS5_reclassification_HEATR3.R
## Reviewer (konsulen) point: under WHO CNS5, an IDH-wildtype diffuse astrocytic
## glioma with TERT promoter mutation, EGFR amplification or chromosome +7/-10 is
## glioblastoma, IDH-wildtype, CNS WHO grade 4 - even if histology says grade 2-3.
##
## This script
##   1. reproduces the primary TCGA grade 2-3 model (HR 1.28, n = 512)
##   2. assigns CNS5 molecular groups with the TCGA pan-glioma table (Ceccarelli 2016)
##   3. refits HEATR3 in CNS5-consistent subsets (IDH-mutant only, without molecular GBM, ...)
##   4. repeats the IDH-mutant analysis in CGGA-693 and pools TCGA + CGGA
## Same files, transforms and standardization as script 04.

suppressPackageStartupMessages({
  library(data.table); library(survival); library(TCGAbiolinks)
})

## ================================ CONFIG ===================================
BASE <- "D:/RESIDENSI/Thesis-PPDS/R"
OUT  <- file.path(BASE, "results_final"); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
find_input <- function(name) {
  hits <- list.files(BASE, recursive = TRUE, full.names = TRUE)
  hits <- hits[basename(hits) == name]
  if (length(hits)) hits[1] else file.path(BASE, name)
}
TCGA_LGG_CLIN <- file.path(BASE, "TCGA_LGG_merged_selected_genes_with_IDH1.csv")
TCGA_COLMAP   <- c(id = "patient_id", OS_time = "OS_time", OS_event = "OS_event",
                   age = "age_at_diagnosis", sex = "gender", IDH = "IDH1_status", HEATR3 = "HEATR3")
CGGA_CLIN_RAW <- find_input("CGGA.mRNAseq_693_clinical.20200506.txt")
CGGA_EXPR_RAW <- find_input("CGGA.mRNAseq_693.RSEM-genes.20200506.txt")

## OPTIONAL: EGFR amplification from UCSC Xena (TCGA.LGG.sampleMap),
## file "Gistic2_CopyNumber_Gistic2_all_thresholded.by_genes" (value 2 = amplification).
## Leave as is if you do not have it; EGFR is then treated as unknown.
EGFR_GISTIC <- find_input("Gistic2_CopyNumber_Gistic2_all_thresholded.by_genes.gz")

## ================================ HELPERS ==================================
LOG <- character(); note <- function(...) { s <- paste0(...); message(s); LOG <<- c(LOG, s) }
fhr <- function(h, l, u) sprintf("%.2f (%.2f-%.2f)", h, l, u)
fp  <- function(p) ifelse(is.na(p), "NA", ifelse(p < 0.001, formatC(p, format = "e", digits = 2), sprintf("%.3f", p)))
pid <- function(x) substr(gsub("[.]", "-", toupper(trimws(x))), 1L, 12L)

fit_row <- function(cohort, label, f, data, term = "H3") {
  if (nrow(data) < 10 || sum(data$OS_event) < 5)
    return(data.table(cohort = cohort, model = label, n = nrow(data), deaths = sum(data$OS_event),
                      HR = NA, lower = NA, upper = NA, p = NA, b = NA, se = NA, HR_CI = "too few events", PH_p = NA))
  m <- coxph(f, data = data); s <- summary(m)
  ph <- tryCatch(cox.zph(m)$table[term, "p"], error = function(e) NA_real_)
  data.table(cohort = cohort, model = label, n = m$n, deaths = m$nevent,
             HR = s$conf.int[term, 1], lower = s$conf.int[term, 3], upper = s$conf.int[term, 4],
             p = s$coefficients[term, "Pr(>|z|)"], b = s$coefficients[term, "coef"],
             se = s$coefficients[term, "se(coef)"],
             HR_CI = fhr(s$conf.int[term, 1], s$conf.int[term, 3], s$conf.int[term, 4]), PH_p = ph)
}
meta_fe <- function(b, se) {
  w <- 1 / se^2; bm <- sum(w * b) / sum(w); sm <- sqrt(1 / sum(w)); Q <- sum(w * (b - bm)^2); k <- length(b) - 1
  c(HR = exp(bm), lo = exp(bm - 1.96 * sm), hi = exp(bm + 1.96 * sm), p = 2 * pnorm(-abs(bm / sm)),
    I2 = if (k > 0 && Q > 0) max(0, (Q - k) / Q) * 100 else 0)
}
yes_no <- function(x, yes, no) {          # map table text to TRUE / FALSE / NA
  x <- tolower(trimws(as.character(x)))
  out <- rep(NA, length(x))
  out[grepl(yes, x)] <- TRUE
  out[grepl(no, x)]  <- FALSE
  out
}

## ================================ 1. TCGA grade 2-3 (as script 04) =========
d0 <- as.data.frame(fread(TCGA_LGG_CLIN, check.names = FALSE))
miss <- setdiff(TCGA_COLMAP, names(d0))
if (length(miss)) stop("Columns not found: ", paste(miss, collapse = ", "))
d <- setNames(d0[, unname(TCGA_COLMAP)], names(TCGA_COLMAP))
d$OS_time <- as.numeric(d$OS_time); d$OS_event <- as.numeric(d$OS_event)
d$age <- as.numeric(d$age)
d$sex <- factor(tolower(trimws(d$sex)), levels = c("female", "male"))
d$IDH <- factor(ifelse(grepl("wild|^wt", d$IDH, ignore.case = TRUE), "wildtype",
                ifelse(grepl("mut", d$IDH, ignore.case = TRUE), "mutant", NA)), levels = c("mutant", "wildtype"))
d$HEATR3 <- as.numeric(d$HEATR3)
d <- d[!is.na(d$OS_time) & d$OS_time > 0 & !is.na(d$OS_event), ]
d <- d[complete.cases(d[, c("OS_time", "OS_event", "age", "sex")]) & is.finite(d$HEATR3), ]
d$H3 <- as.numeric(scale(d$HEATR3))      # z over the whole cohort: same SD unit in every subset
d$patient <- pid(d$id)
if (anyDuplicated(d$patient)) stop("Duplicate patient IDs")
note("TCGA grade 2-3: n = ", nrow(d), ", deaths = ", sum(d$OS_event),
     ", IDH1 mutant/wildtype = ", sum(d$IDH %in% "mutant"), "/", sum(d$IDH %in% "wildtype"),
     "  (manuscript: 512 / 126; 390 / 122)")

## ================================ 2. CNS5 molecular groups =================
sub <- as.data.frame(TCGAquery_subtype(tumor = "lgg"))
sub <- sub[!duplicated(sub$patient), ]
keep <- c("patient", "Histology", "Grade", "IDH.status", "X1p.19q.codeletion",
          "TERT.promoter.status", "Chr.7.gain.Chr.10.loss", "IDH.codel.subtype")
d <- merge(d, sub[, keep], by = "patient", all.x = TRUE)
note("Matched to pan-glioma table: ", sum(!is.na(d$IDH.status) | !is.na(d$Histology)), " of ", nrow(d))
print(table(IDH1_file = d$IDH, PanGlioma = d$IDH.status, useNA = "ifany"))

d$TERTp  <- yes_no(d$TERT.promoter.status, "^mut", "^wt|wild")
d$chr710 <- yes_no(d$Chr.7.gain.Chr.10.loss, "gain|^yes|^1$|true", "^no|^0$|false")
d$codel  <- yes_no(d$X1p.19q.codeletion, "^codel", "non")
print(table(TERT = d$TERT.promoter.status, useNA = "ifany"))
print(table(chr7_10 = d$Chr.7.gain.Chr.10.loss, useNA = "ifany"))
print(table(codel = d$X1p.19q.codeletion, useNA = "ifany"))

d$EGFRamp <- NA
if (file.exists(EGFR_GISTIC)) {
  g <- fread(EGFR_GISTIC, data.table = FALSE, check.names = FALSE)
  row <- g[toupper(g[[1]]) == "EGFR", -1, drop = FALSE]
  if (nrow(row)) {
    bc <- names(row); keep_bc <- grepl("-01", bc)
    v <- setNames(as.numeric(row[1, keep_bc]), pid(bc[keep_bc]))
    d$EGFRamp <- ifelse(is.na(v[d$patient]), NA, v[d$patient] >= 2)
    note("EGFR amplification (GISTIC = 2): ", sum(d$EGFRamp %in% TRUE), " of ", sum(!is.na(d$EGFRamp)), " with data")
  }
} else note("EGFR GISTIC file not found: EGFR amplification treated as unknown")

## IDH status for classification: pan-glioma IDH (IDH1 + IDH2) where available, else IDH1 file
d$IDH_cns5 <- ifelse(d$IDH.status %in% "Mutant", "mutant",
              ifelse(d$IDH.status %in% "WT", "wildtype", as.character(d$IDH)))
mol_gbm <- (d$TERTp %in% TRUE) | (d$chr710 %in% TRUE) | (d$EGFRamp %in% TRUE)
all_neg <- (d$TERTp %in% FALSE) & (d$chr710 %in% FALSE) & !(d$EGFRamp %in% TRUE)
d$CNS5 <- with(d, ifelse(IDH_cns5 %in% "mutant" & codel %in% TRUE,  "Oligodendroglioma, IDH-mutant, 1p/19q-codeleted",
                  ifelse(IDH_cns5 %in% "mutant",                     "Astrocytoma, IDH-mutant",
                  ifelse(IDH_cns5 %in% "wildtype" & mol_gbm,         "Glioblastoma, IDH-wildtype (molecular)",
                  ifelse(IDH_cns5 %in% "wildtype" & all_neg,         "IDH-wildtype, no GBM marker detected",
                  ifelse(IDH_cns5 %in% "wildtype",                   "IDH-wildtype, markers incomplete",
                                                                   "IDH unknown"))))))
cnt <- as.data.table(d)[, .(n = .N, deaths = sum(OS_event)), by = CNS5][order(-n)]
note("CNS5 groups (TCGA 'grade 2-3'):"); for (i in seq_len(nrow(cnt))) note("  ", cnt$CNS5[i], ": n = ", cnt$n[i], ", deaths = ", cnt$deaths[i])
note("Molecular GBM criteria among IDH-wildtype: TERTp mut = ", sum(d$IDH_cns5 %in% "wildtype" & d$TERTp %in% TRUE),
     "; +7/-10 = ", sum(d$IDH_cns5 %in% "wildtype" & d$chr710 %in% TRUE),
     "; EGFR amp = ", sum(d$IDH_cns5 %in% "wildtype" & d$EGFRamp %in% TRUE))
note("NOTE: CDKN2A/B homozygous deletion (which makes an IDH-mutant astrocytoma grade 4) is not applied.")

## ================================ 3. HEATR3 models, TCGA ===================
dt <- as.data.table(d)
idhm <- dt[IDH_cns5 == "mutant"]
nogbm <- dt[!CNS5 %in% "Glioblastoma, IDH-wildtype (molecular)" & IDH_cns5 %in% c("mutant", "wildtype")]
R <- rbind(
  fit_row("TCGA", "1. Primary model as manuscript: all, age + sex, strata(IDH1)",
          Surv(OS_time, OS_event) ~ H3 + age + sex + strata(IDH), dt[!is.na(IDH)]),
  fit_row("TCGA", "2. IDH-mutant only (CNS5 grade 2-3), age + sex",
          Surv(OS_time, OS_event) ~ H3 + age + sex, idhm),
  fit_row("TCGA", "3. IDH-mutant only, age + sex, strata(1p/19q)",
          Surv(OS_time, OS_event) ~ H3 + age + sex + strata(codel), idhm[!is.na(codel)]),
  fit_row("TCGA", "4. Astrocytoma, IDH-mutant only, age + sex",
          Surv(OS_time, OS_event) ~ H3 + age + sex, dt[CNS5 == "Astrocytoma, IDH-mutant"]),
  fit_row("TCGA", "5. Oligodendroglioma only, age + sex",
          Surv(OS_time, OS_event) ~ H3 + age + sex, dt[CNS5 == "Oligodendroglioma, IDH-mutant, 1p/19q-codeleted"]),
  fit_row("TCGA", "6. Excluding molecular GBM, age + sex, strata(IDH)",
          Surv(OS_time, OS_event) ~ H3 + age + sex + strata(IDH_cns5), nogbm),
  fit_row("TCGA", "7. Molecular GBM (reclassified) only, age + sex",
          Surv(OS_time, OS_event) ~ H3 + age + sex, dt[CNS5 == "Glioblastoma, IDH-wildtype (molecular)"]),
  fit_row("TCGA", "8. All IDH-wildtype, age + sex",
          Surv(OS_time, OS_event) ~ H3 + age + sex, dt[IDH_cns5 == "wildtype"])
)
## time-varying HEATR3 in IDH-mutant only (manuscript showed an early effect)
tv <- tryCatch({
  m <- coxph(Surv(OS_time, OS_event) ~ H3 + tt(H3) + age + sex, data = idhm,
             tt = function(x, t, ...) x * (log1p(t / 365.25) - log(2)))
  b <- coef(m); V <- vcov(m)
  rbindlist(lapply(c(1, 3, 5), function(y) {
    L <- setNames(numeric(length(b)), names(b)); L["H3"] <- 1; L["tt(H3)"] <- log1p(y) - log(2)
    est <- sum(L * b); se <- sqrt(drop(t(L) %*% V %*% L))
    data.table(year = y, HR = exp(est), lo = exp(est - 1.96 * se), hi = exp(est + 1.96 * se), p = 2 * pnorm(-abs(est / se)))
  }))
}, error = function(e) { note("time-varying model failed: ", conditionMessage(e)); NULL })
if (!is.null(tv)) for (i in seq_len(nrow(tv)))
  note(sprintf("TCGA IDH-mutant, time-varying HEATR3 at %d y: HR %s, p = %s", tv$year[i], fhr(tv$HR[i], tv$lo[i], tv$hi[i]), fp(tv$p[i])))
mx <- coxph(Surv(OS_time, OS_event) ~ H3 * IDH_cns5 + age + sex, data = nogbm)
note("HEATR3 x IDH interaction after removing molecular GBM: p = ",
     fp(summary(mx)$coefficients["H3:IDH_cns5wildtype", "Pr(>|z|)"]))

## ================================ 4. CGGA-693 IDH-mutant (as script 04) ====
cg <- NULL
if (file.exists(CGGA_CLIN_RAW) && file.exists(CGGA_EXPR_RAW)) {
  cc <- as.data.frame(fread(CGGA_CLIN_RAW, check.names = FALSE)); names(cc) <- make.names(names(cc))
  cens_col  <- grep("^Censor", names(cc), value = TRUE)[1]
  codel_col <- grep("1p19q", names(cc), value = TRUE)[1]
  cc <- cc[which(tolower(trimws(cc$PRS_type)) == "primary" &
                 toupper(trimws(cc$Grade)) %in% c("II", "III", "WHO II", "WHO III", "2", "3")), ]
  cg <- data.frame(id = trimws(cc$CGGA_ID), OS_time = as.numeric(cc$OS), OS_event = as.numeric(cc[[cens_col]]),
                   age = as.numeric(cc$Age), sex = factor(tolower(trimws(cc$Gender)), levels = c("female", "male")),
                   IDH = ifelse(grepl("wild", cc$IDH_mutation_status, ignore.case = TRUE), "wildtype",
                         ifelse(grepl("mut", cc$IDH_mutation_status, ignore.case = TRUE), "mutant", NA)),
                   codel = ifelse(grepl("non", cc[[codel_col]], ignore.case = TRUE), FALSE,
                           ifelse(grepl("codel", cc[[codel_col]], ignore.case = TRUE), TRUE, NA)))
  cg <- cg[!is.na(cg$OS_time) & cg$OS_time > 0 & !is.na(cg$OS_event), ]
  ex <- fread(CGGA_EXPR_RAW, data.table = FALSE, check.names = FALSE)
  h <- ex[toupper(trimws(ex[[1]])) == "HEATR3", -1, drop = FALSE]
  cg$HEATR3 <- as.numeric(h[1, match(cg$id, trimws(names(h)))])   # RSEM, original scale (as script 04)
  cg <- cg[complete.cases(cg[, c("OS_time", "OS_event", "age", "sex")]) & is.finite(cg$HEATR3), ]
  cg$H3 <- as.numeric(scale(cg$HEATR3))
  cg <- as.data.table(cg)
  note("CGGA-693 grade 2-3 with expression, age, sex: n = ", nrow(cg), ", deaths = ", sum(cg$OS_event),
       "; IDH mutant/wildtype/NA = ", sum(cg$IDH %in% "mutant"), "/", sum(cg$IDH %in% "wildtype"), "/", sum(is.na(cg$IDH)))
  R <- rbind(R,
    fit_row("CGGA-693", "1. Primary model: known IDH, age + sex, strata(IDH)",
            Surv(OS_time, OS_event) ~ H3 + age + sex + strata(IDH), cg[!is.na(IDH)]),
    fit_row("CGGA-693", "2. IDH-mutant only (CNS5 grade 2-3), age + sex",
            Surv(OS_time, OS_event) ~ H3 + age + sex, cg[IDH %in% "mutant"]),
    fit_row("CGGA-693", "3. IDH-mutant only, age + sex, strata(1p/19q)",
            Surv(OS_time, OS_event) ~ H3 + age + sex + strata(codel), cg[IDH %in% "mutant" & !is.na(codel)]))
  note("CGGA has no TERT / EGFR / +7/-10 data here: IDH-wildtype tumors cannot be reclassified; use IDH-mutant only.")
} else note("CGGA files not found: CGGA part skipped")

## pooled IDH-mutant estimate, TCGA + CGGA (fixed effect)
pm <- R[grepl("^2\\. IDH-mutant only", model) & !is.na(b)]
if (nrow(pm) == 2) {
  m <- meta_fe(pm$b, pm$se)
  note(sprintf("Pooled IDH-mutant grade 2-3 (TCGA + CGGA, fixed effect): HR %s, p = %s, I2 = %.0f%%",
               fhr(m["HR"], m["lo"], m["hi"]), fp(m["p"]), m["I2"]))
}

## ================================ 5. Save ==================================
show <- R[, .(cohort, model, n, deaths, HR_CI, p = fp(p), PH_p = fp(PH_p))]
print(show, row.names = FALSE)
fwrite(R, file.path(OUT, "CNS5_HEATR3_models.csv"))
fwrite(cnt, file.path(OUT, "CNS5_groups_TCGA_grade2-3.csv"))
fwrite(dt[, .(patient, OS_time, OS_event, age, sex, HEATR3, IDH1_file = IDH, IDH_panglioma = IDH.status,
              codel, TERTp, chr710, EGFRamp, CNS5, Histology, Grade)],
       file.path(OUT, "CNS5_TCGA_grade2-3_patient_table.csv"))
writeLines(c(LOG, "", capture.output(print(show, row.names = FALSE))), file.path(OUT, "SUMMARY_CNS5.txt"))
note("Done. Files in ", OUT)
