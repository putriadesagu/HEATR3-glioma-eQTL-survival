## 10_CNS5_full_reanalysis.R
## Full reanalysis of the HEATR3 manuscript under WHO CNS5 molecular classification.
##
## CNS5 groups in the TCGA "grade 2-3" cohort (pan-glioma table + GISTIC2):
##   Oligodendroglioma, IDH-mutant, 1p/19q-codeleted                  -> CNS5 grade 2-3
##   Astrocytoma, IDH-mutant, no CDKN2A/B homozygous deletion          -> CNS5 grade 2-3
##   Astrocytoma, IDH-mutant, CDKN2A/B homozygous deletion             -> CNS5 grade 4
##   Glioblastoma, IDH-wildtype (TERT promoter, EGFR amp or +7/-10)    -> CNS5 grade 4
##   IDH-wildtype without GBM marker / incomplete                      -> reported, not analysed
## Primary analysis set ("CNS5 grade 2-3") = IDH-mutant gliomas without the grade 4 criterion.
## TCGA grade 4 cohort (n = 257) is unchanged (all are CNS5 grade 4).
##
## Outputs (folder results_cns5):
##   T0  CNS5 composition + HEATR3 by group (+ Fig S boxplot)
##   T1  six genes: CNS5 grade 2-3 vs TCGA grade 4, gene x cohort interaction  (+ Fig 3)
##   T2  HEATR3 in TCGA CNS5 grade 2-3: constant HR, PH, time-varying, subgroups
##   T3  CGGA-693 IDH-mutant replication + fixed-effect pooling
##   Fig 4 Kaplan-Meier by CNS5 group
##   T4  proliferation adjustment, time-varying with proliferation, added value  (+ Fig 5)
##   T5  genome-wide ranking of HEATR3 in CNS5 grade 2-3 (optional, slow)
##   TS  HEATR3 in LGG-derived CNS5 grade 4 tumors
## Same files, transforms and standardization as scripts 04, 05 and 09.

suppressPackageStartupMessages({
  library(data.table); library(survival); library(ggplot2); library(patchwork); library(TCGAbiolinks)
})

## ================================ CONFIG ===================================
BASE <- "D:/RESIDENSI/Thesis-PPDS/R"
OUT  <- file.path(BASE, "results_cns5"); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
find_input <- function(name) {
  hits <- list.files(BASE, recursive = TRUE, full.names = TRUE)
  hits <- hits[basename(hits) == name]
  if (length(hits)) hits[1] else file.path(BASE, name)
}
TCGA_LGG_CLIN <- file.path(BASE, "TCGA_LGG_merged_selected_genes_with_IDH1.csv")
TCGA_LGG_EXPR <- find_input("LGG_expression_xena.tsv.gz")
TCGA_GBM_CLIN <- file.path(BASE, "TCGA_GBM_merged.csv")
GISTIC        <- find_input("Gistic2_CopyNumber_Gistic2_all_thresholded.by_genes.gz")
CGGA_CLIN_RAW <- find_input("CGGA.mRNAseq_693_clinical.20200506.txt")
CGGA_EXPR_RAW <- find_input("CGGA.mRNAseq_693.RSEM-genes.20200506.txt")
COLMAP <- c(id = "patient_id", OS_time = "OS_time", OS_event = "OS_event",
            age = "age_at_diagnosis", sex = "gender")

GENES  <- c("HEATR3", "LMF1", "EGFR", "RTEL1", "SLC16A8", "MIR4300HG")
PROLIF <- c("MKI67", "TOP2A", "CCNB1", "CDK1", "BUB1", "PCNA", "MCM2", "AURKA", "CCNA2", "TPX2")
YEARS  <- c(1, 3, 5)
RUN_RANKING <- FALSE       # T5: ~17,000 Cox models, a few minutes; set FALSE to skip
DPI <- 600
for (f in c(TCGA_LGG_CLIN, TCGA_LGG_EXPR, TCGA_GBM_CLIN, GISTIC))
  if (!file.exists(f)) stop("Input not found: ", f)

## ================================ HELPERS ==================================
LOG <- character(); note <- function(...) { s <- paste0(...); message(s); LOG <<- c(LOG, s) }
fhr <- function(h, l, u) sprintf("%.2f (%.2f\u2013%.2f)", h, l, u)
fp  <- function(p) ifelse(is.na(p), "NA", ifelse(p < 0.001, formatC(p, format = "e", digits = 2), sprintf("%.3f", p)))
pid <- function(x) substr(gsub("[.]", "-", toupper(trimws(x))), 1L, 12L)
zs  <- function(x) as.numeric(scale(x))
TT  <- function(x, t, ...) x * (log1p(t / 365.25) - log(2))      # time basis as script 04

cox_row <- function(label, f, data, term = "H3", ...) {
  base <- data.table(model = label, n = nrow(data), deaths = sum(data$OS_event), ...)
  if (nrow(data) < 10 || sum(data$OS_event) < 5)
    return(cbind(base, HR = NA_real_, lo = NA_real_, hi = NA_real_, p = NA_real_, b = NA_real_, se = NA_real_, PH_p = NA_real_))
  m <- coxph(f, data = data); s <- summary(m)
  ph <- tryCatch(cox.zph(m)$table[term, "p"], error = function(e) NA_real_)
  base$n <- m$n; base$deaths <- m$nevent
  cbind(base, HR = s$conf.int[term, 1], lo = s$conf.int[term, 3], hi = s$conf.int[term, 4],
        p = s$coefficients[term, "Pr(>|z|)"], b = s$coefficients[term, "coef"],
        se = s$coefficients[term, "se(coef)"], PH_p = ph)
}
meta_fe <- function(b, se) {
  w <- 1 / se^2; bm <- sum(w * b) / sum(w); sm <- sqrt(1 / sum(w)); Q <- sum(w * (b - bm)^2); k <- length(b) - 1
  data.table(HR = exp(bm), lo = exp(bm - 1.96 * sm), hi = exp(bm + 1.96 * sm), p = 2 * pnorm(-abs(bm / sm)),
             Q_p = if (k > 0) 1 - pchisq(Q, k) else NA_real_, I2 = if (k > 0 && Q > 0) max(0, (Q - k) / Q) * 100 else 0)
}
tv_hr <- function(fit, years = YEARS) {
  b <- coef(fit); V <- vcov(fit)
  rbindlist(lapply(years, function(y) {
    L <- setNames(numeric(length(b)), names(b)); L["H3"] <- 1; L["tt(H3)"] <- log1p(y) - log(2)
    est <- sum(L * b); se <- sqrt(drop(t(L) %*% V %*% L))
    data.table(year = y, HR = exp(est), lo = exp(est - 1.96 * se), hi = exp(est + 1.96 * se), p = 2 * pnorm(-abs(est / se)))
  }))
}
read_matrix <- function(f) {                       # genes x samples, first column = symbol
  d <- fread(f, data.table = FALSE, check.names = FALSE)
  g <- toupper(trimws(as.character(d[[1]])))
  m <- as.matrix(d[, -1, drop = FALSE]); storage.mode(m) <- "numeric"; rownames(m) <- g
  m[!is.na(g) & g != "" & !duplicated(g) & !duplicated(g, fromLast = TRUE), , drop = FALSE]
}
tcga_cols <- function(m) {                          # keep primary tumours, columns -> patient IDs
  bc <- gsub("[.]", "-", toupper(colnames(m)))
  keep <- nchar(bc) == 12L | grepl("^TCGA-.{2}-.{4}-01", bc)
  m <- m[, keep, drop = FALSE]; colnames(m) <- pid(colnames(m))
  m[, !duplicated(colnames(m)), drop = FALSE]
}
prolif_score <- function(ex, ids) {                 # as script 04: z per gene, mean, z
  pg <- intersect(PROLIF, rownames(ex)); x <- ex[pg, ids, drop = FALSE]
  pg <- pg[apply(x, 1, function(v) all(is.finite(v)) && sd(v) > 0)]
  list(score = zs(colMeans(t(scale(t(x[pg, , drop = FALSE]))))), genes = pg)
}
save_fig <- function(p, name, w, h) {
  ggsave(file.path(OUT, paste0(name, ".tiff")), p, width = w, height = h, dpi = DPI, compression = "lzw")
  pdf_path <- file.path(OUT, paste0(name, ".pdf"))
  if (file.exists(pdf_path) && !suppressWarnings(file.remove(pdf_path))) {
    pdf_path <- file.path(OUT, paste0(name, "_new.pdf"))       # original is open in a PDF viewer
    message("PDF is open elsewhere; saving as ", basename(pdf_path))
    if (file.exists(pdf_path)) suppressWarnings(file.remove(pdf_path))
  }
  tryCatch(ggsave(pdf_path, p, width = w, height = h, device = grDevices::pdf),
           error = function(e) message("Could not write ", basename(pdf_path), " (close it and rerun); TIFF was saved."))
}
yes_no <- function(x, yes, no) {
  x <- tolower(trimws(as.character(x))); out <- rep(NA, length(x))
  out[grepl(yes, x)] <- TRUE; out[grepl(no, x)] <- FALSE; out
}

## ================================ 1. TCGA grade 2-3 data ===================
d0 <- as.data.frame(fread(TCGA_LGG_CLIN, check.names = FALSE))
miss <- setdiff(c(COLMAP, "IDH1_status"), names(d0)); if (length(miss)) stop("LGG columns not found: ", paste(miss, collapse = ", "))
lgg <- setNames(d0[, unname(COLMAP)], names(COLMAP))
lgg$IDH1_file <- d0$IDH1_status
for (g in intersect(GENES, names(d0))) lgg[[g]] <- suppressWarnings(as.numeric(d0[[g]]))   # as provided
lgg$patient <- pid(lgg$id)
lgg$OS_time <- as.numeric(lgg$OS_time); lgg$OS_event <- as.numeric(lgg$OS_event)
lgg$age <- as.numeric(lgg$age)
lgg$sex <- factor(tolower(trimws(lgg$sex)), levels = c("female", "male"))
lex <- tcga_cols(read_matrix(TCGA_LGG_EXPR))
for (g in setdiff(GENES, names(lgg))) if (g %in% rownames(lex)) {
  lgg[[g]] <- as.numeric(lex[g, match(lgg$patient, colnames(lex))]); note("LGG ", g, ": from Xena matrix (as provided)")
}
lgg <- lgg[!is.na(lgg$OS_time) & lgg$OS_time > 0 & !is.na(lgg$OS_event) &
           complete.cases(lgg[, c("age", "sex")]) & is.finite(lgg$HEATR3), ]
if (anyDuplicated(lgg$patient)) stop("Duplicate LGG patients")
lgg$H3 <- zs(lgg$HEATR3)                          # z over the whole cohort, as the manuscript
ids_x <- lgg$patient[lgg$patient %in% colnames(lex)]
ps_t <- prolif_score(lex, ids_x)
lgg$prolif <- ps_t$score[match(lgg$patient, ids_x)]
lgg$MKI67z <- if ("MKI67" %in% rownames(lex)) { v <- lex["MKI67", ids_x]; zs(v)[match(lgg$patient, ids_x)] } else NA_real_
note("TCGA proliferation genes: ", paste(ps_t$genes, collapse = ","))
note("TCGA grade 2-3 loaded: n = ", nrow(lgg), ", deaths = ", sum(lgg$OS_event), " (expected 512 / 126)")

## ---- molecular markers ------------------------------------------------------
sub <- as.data.frame(TCGAquery_subtype(tumor = "lgg")); sub <- sub[!duplicated(sub$patient), ]
lgg <- merge(lgg, sub[, c("patient", "Histology", "Grade", "IDH.status", "X1p.19q.codeletion",
                          "TERT.promoter.status", "Chr.7.gain.Chr.10.loss")], by = "patient", all.x = TRUE)
gis <- tcga_cols(read_matrix(GISTIC))
gv  <- function(gene) if (gene %in% rownames(gis)) gis[gene, match(lgg$patient, colnames(gis))] else rep(NA_real_, nrow(lgg))
lgg$EGFRamp  <- ifelse(is.na(gv("EGFR")), NA, gv("EGFR") >= 2)
cdk <- pmin(gv("CDKN2A"), gv("CDKN2B"), na.rm = TRUE)
lgg$CDKN2Ahd <- ifelse(is.na(cdk), NA, cdk <= -2)
lgg$TERTp  <- yes_no(lgg$TERT.promoter.status, "^mut", "^wt|wild")
lgg$chr710 <- yes_no(lgg$Chr.7.gain.Chr.10.loss, "gain|^yes|^1$|true", "^no|^0$|false")
lgg$codel  <- yes_no(lgg$X1p.19q.codeletion, "^codel", "non")
lgg$IDH <- ifelse(lgg$IDH.status %in% "Mutant", "mutant", ifelse(lgg$IDH.status %in% "WT", "wildtype",
           ifelse(grepl("mut", lgg$IDH1_file, ignore.case = TRUE), "mutant",
           ifelse(grepl("wild|^wt", lgg$IDH1_file, ignore.case = TRUE), "wildtype", NA))))
mol_gbm <- lgg$TERTp %in% TRUE | lgg$chr710 %in% TRUE | lgg$EGFRamp %in% TRUE
no_mark <- lgg$TERTp %in% FALSE & lgg$chr710 %in% FALSE & !(lgg$EGFRamp %in% TRUE)
lgg$CNS5 <- with(lgg,
  ifelse(IDH %in% "mutant" & codel %in% TRUE,                    "Oligodendroglioma, IDH-mutant, 1p/19q-codeleted",
  ifelse(IDH %in% "mutant" & CDKN2Ahd %in% TRUE,                 "Astrocytoma, IDH-mutant, CNS WHO grade 4",
  ifelse(IDH %in% "mutant",                                       "Astrocytoma, IDH-mutant, grade 2-3",
  ifelse(IDH %in% "wildtype" & mol_gbm,                          "Glioblastoma, IDH-wildtype",
  ifelse(IDH %in% "wildtype" & no_mark,                          "IDH-wildtype, no GBM marker",
  ifelse(IDH %in% "wildtype",                                    "IDH-wildtype, markers incomplete", "IDH unknown")))))))
lgg$set <- ifelse(lgg$CNS5 %in% c("Oligodendroglioma, IDH-mutant, 1p/19q-codeleted", "Astrocytoma, IDH-mutant, grade 2-3"), "CNS5 grade 2-3",
           ifelse(lgg$CNS5 %in% c("Glioblastoma, IDH-wildtype", "Astrocytoma, IDH-mutant, CNS WHO grade 4"), "CNS5 grade 4", "other"))
lgg$codel_s <- factor(ifelse(is.na(lgg$codel), "unknown", ifelse(lgg$codel, "codel", "non-codel")))
lgg <- as.data.table(lgg)
note("IDH (pan-glioma, IDH1 file as fallback): mutant = ", sum(lgg$IDH %in% "mutant"), ", wildtype = ", sum(lgg$IDH %in% "wildtype"))
note("CDKN2A/B homozygous deletion among IDH-mutant non-codel: ",
     sum(lgg$IDH %in% "mutant" & !(lgg$codel %in% TRUE) & lgg$CDKN2Ahd %in% TRUE))

## ---- T0: composition and HEATR3 by group -----------------------------------
T0 <- lgg[, .(n = .N, deaths = sum(OS_event), median_age = median(age), HEATR3_z_mean = mean(H3),
              HEATR3_z_median = median(H3)), by = .(set, CNS5)][order(set, -n)]
kw <- kruskal.test(H3 ~ factor(CNS5), data = lgg[!CNS5 %in% "IDH unknown"])
note("T0 HEATR3 differs across CNS5 groups: Kruskal-Wallis p = ", fp(kw$p.value))
print(T0); fwrite(T0, file.path(OUT, "T0_CNS5_composition_HEATR3.csv"))
lev <- T0[order(-HEATR3_z_median)]$CNS5
p0 <- ggplot(lgg[!CNS5 %in% "IDH unknown"], aes(x = factor(CNS5, levels = rev(lev)), y = H3)) +
  geom_boxplot(outlier.shape = NA, fill = "grey90", width = 0.6) +
  geom_jitter(width = 0.15, size = 0.6, alpha = 0.5) + coord_flip() +
  labs(x = NULL, y = "HEATR3 expression (z-score, TCGA cohort)",
       caption = paste0("Kruskal-Wallis p = ", fp(kw$p.value))) +
  theme_classic(base_size = 9)
save_fig(p0, "FigS_HEATR3_by_CNS5_group", 6.5, 3)

G23  <- lgg[set == "CNS5 grade 2-3"]
G4L  <- lgg[set == "CNS5 grade 4"]
## HEATR3 is re-standardized within each analysis set ("standardized within each cohort");
## T0 above uses the whole-cohort z. HR per SD is therefore slightly smaller than in script 09.
G23[, H3 := zs(HEATR3)]; G4L[, H3 := zs(HEATR3)]
note("Primary set, TCGA CNS5 grade 2-3: n = ", nrow(G23), ", deaths = ", sum(G23$OS_event),
     "; LGG-derived CNS5 grade 4: n = ", nrow(G4L), ", deaths = ", sum(G4L$OS_event))

## ================================ 2. TCGA grade 4 (as script 05) ==========
g0 <- as.data.frame(fread(TCGA_GBM_CLIN, check.names = FALSE))
gbm <- setNames(g0[, unname(COLMAP)], names(COLMAP))
for (g in intersect(GENES, names(g0))) {
  x <- suppressWarnings(as.numeric(g0[[g]])); if (any(x < 0, na.rm = TRUE)) stop("Negative ", g)
  gbm[[g]] <- log2(x + 1)
}
gbm$patient <- pid(gbm$id)
gbm$OS_time <- as.numeric(gbm$OS_time); gbm$OS_event <- as.numeric(gbm$OS_event)
gbm$age <- as.numeric(gbm$age) / 365.25
gbm$sex <- factor(tolower(trimws(gbm$sex)), levels = c("female", "male"))
gbm <- as.data.table(gbm[is.finite(gbm$OS_time) & !is.na(gbm$OS_event), ])

## ================================ 3. T1 + Fig 3: six genes ================
gene_cox <- function(d, g, cohort, rhs_adj) {
  ok <- is.finite(d[[g]]); if (sum(ok) < 30) return(NULL)
  ref <- d[[g]][ok]; dd <- d[ok]; dd$x <- (dd[[g]] - mean(ref)) / sd(ref)
  dd <- dd[!is.na(age) & !is.na(sex)]
  rbind(cox_row("univariate", Surv(OS_time, OS_event) ~ x, dd, term = "x", gene = g, cohort = cohort),
        cox_row("adjusted", as.formula(paste("Surv(OS_time, OS_event) ~ x +", rhs_adj)), dd, term = "x", gene = g, cohort = cohort))
}
T1 <- rbindlist(c(lapply(GENES, function(g) gene_cox(G23, g, "TCGA CNS5 grade 2-3", "age + sex + strata(codel_s)")),
                  lapply(GENES, function(g) gene_cox(gbm, g, "TCGA grade 4", "age + sex"))), fill = TRUE)
T1[, FDR := p.adjust(p, "BH"), by = .(cohort, model)]
## gene x cohort interaction (adjusted, each cohort standardized within itself)
int <- rbindlist(lapply(GENES, function(g) {
  if (!g %in% names(G23) || !g %in% names(gbm)) { note("Interaction skipped for ", g, ": not in both cohorts"); return(NULL) }
  a <- G23[is.finite(G23[[g]])]; b <- gbm[is.finite(gbm[[g]]) & !is.na(age) & !is.na(sex)]
  if (nrow(a) < 30 || nrow(b) < 30) return(NULL)
  P <- rbind(data.table(OS_time = a$OS_time, OS_event = a$OS_event, age = a$age, sex = a$sex, x = zs(a[[g]]),
                        cohort = "g23", st = paste0("g23_", a$codel_s)),
             data.table(OS_time = b$OS_time, OS_event = b$OS_event, age = b$age, sex = b$sex, x = zs(b[[g]]),
                        cohort = "g4", st = "g4"))
  P$cohort <- factor(P$cohort, levels = c("g23", "g4"))
  m <- coxph(Surv(OS_time, OS_event) ~ x + x:cohort + age + sex + strata(st), data = P)
  s <- summary(m); i <- "x:cohortg4"
  data.table(gene = g, ratio_HR_grade4_vs_grade23 = s$conf.int[i, 1], lo = s$conf.int[i, 3], hi = s$conf.int[i, 4],
             p_interaction = s$coefficients[i, "Pr(>|z|)"])
}))
note("T1 HEATR3 adjusted, CNS5 grade 2-3: ", with(T1[gene == "HEATR3" & model == "adjusted" & cohort == "TCGA CNS5 grade 2-3"], paste0(fhr(HR, lo, hi), ", p = ", fp(p))))
note("T1 HEATR3 grade 4 vs grade 2-3 ratio of HRs: ", with(int[gene == "HEATR3"], paste0(fhr(ratio_HR_grade4_vs_grade23, lo, hi), ", p = ", fp(p_interaction))))
fwrite(T1, file.path(OUT, "T1_six_genes_CNS5.csv")); fwrite(int, file.path(OUT, "T1_gene_by_cohort_interaction.csv"))

fd <- T1[model == "adjusted"]
fd[, gene := factor(gene, levels = rev(GENES))]
fd[, sig := !is.na(FDR) & FDR < 0.05]
fd[, panel := factor(paste0(cohort, " (n = ", n, ")"), levels = unique(paste0(cohort, " (n = ", n, ")")))]
p3 <- ggplot(fd, aes(x = HR, y = gene)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey50") +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, linewidth = 0.5) +
  geom_point(aes(shape = sig), size = 2.2, fill = "black") +
  geom_text(aes(label = sprintf("%.2f", HR)), vjust = -1.2, size = 2.6) +
  scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1), guide = "none") +
  scale_x_log10(breaks = c(0.7, 0.8, 0.9, 1, 1.2, 1.5, 2), labels = c("0.7", "0.8", "0.9", "1.0", "1.2", "1.5", "2.0")) +
  facet_wrap(~ panel, nrow = 1) +
  labs(x = "Hazard ratio per 1 SD higher expression (age- and sex-adjusted, log scale)", y = NULL,
       caption = "Filled: Benjamini-Hochberg FDR < 0.05 within cohort. CNS5 grade 2-3 model stratified by 1p/19q.") +
  theme_classic(base_size = 9) + theme(strip.background = element_blank(), strip.text = element_text(face = "bold"))
save_fig(p3, "Fig3_forest_CNS5", 7, 3)

## ================================ 4. T2: HEATR3 in TCGA CNS5 grade 2-3 ====
m_tv0 <- coxph(Surv(OS_time, OS_event) ~ H3 + age + tt(age) + sex + strata(codel_s), data = G23, tt = TT)
m_tv1 <- coxph(Surv(OS_time, OS_event) ~ H3 + tt(H3) + age + tt(age) + sex + strata(codel_s), data = G23, tt = TT)
lr <- 2 * (m_tv1$loglik[2] - m_tv0$loglik[2]); lr_p <- 1 - pchisq(lr, 1)
tvT <- tv_hr(m_tv1)
mint <- coxph(Surv(OS_time, OS_event) ~ H3 * codel_s + age + sex, data = droplevels(G23[codel_s != "unknown"]))
T2 <- rbind(
  cox_row("Primary: age + sex, strata(1p/19q)",      Surv(OS_time, OS_event) ~ H3 + age + sex + strata(codel_s), G23),
  cox_row("age + sex, 1p/19q as covariate",          Surv(OS_time, OS_event) ~ H3 + age + sex + codel_s, G23),
  cox_row("age + sex (no 1p/19q)",                   Surv(OS_time, OS_event) ~ H3 + age + sex, G23),
  cox_row("Astrocytoma, IDH-mutant, grade 2-3 only", Surv(OS_time, OS_event) ~ H3 + age + sex, G23[CNS5 == "Astrocytoma, IDH-mutant, grade 2-3"]),
  cox_row("Oligodendroglioma only",                  Surv(OS_time, OS_event) ~ H3 + age + sex, G23[CNS5 == "Oligodendroglioma, IDH-mutant, 1p/19q-codeleted"]),
  cox_row("Primary model, histological grade 3 only", Surv(OS_time, OS_event) ~ H3 + age + sex + strata(codel_s), G23[Grade %in% "G3"]),
  cox_row("Primary model, histological grade 2 only", Surv(OS_time, OS_event) ~ H3 + age + sex + strata(codel_s), G23[Grade %in% "G2"]),
  fill = TRUE)
note(sprintf("T2 HEATR3 x time: LR chi2 = %.2f, p = %s", lr, fp(lr_p)))
for (i in seq_len(nrow(tvT))) note(sprintf("T2 time-varying HR at %d y: %s, p = %s", tvT$year[i], fhr(tvT$HR[i], tvT$lo[i], tvT$hi[i]), fp(tvT$p[i])))
note("T2 HEATR3 x 1p/19q interaction: p = ", fp(summary(mint)$coefficients["H3:codel_snon-codel", "Pr(>|z|)"]))
fwrite(T2, file.path(OUT, "T2_HEATR3_TCGA_CNS5_grade2-3.csv")); fwrite(tvT, file.path(OUT, "T2_time_varying_TCGA.csv"))

## ================================ 5. CGGA-693 =============================
cg <- NULL; cex <- NULL
if (file.exists(CGGA_CLIN_RAW) && file.exists(CGGA_EXPR_RAW)) {
  cc <- as.data.frame(fread(CGGA_CLIN_RAW, check.names = FALSE)); names(cc) <- make.names(names(cc))
  cens_col <- grep("^Censor", names(cc), value = TRUE)[1]; codel_col <- grep("1p19q", names(cc), value = TRUE)[1]
  cc <- cc[which(tolower(trimws(cc$PRS_type)) == "primary" &
                 toupper(trimws(cc$Grade)) %in% c("II", "III", "WHO II", "WHO III", "2", "3")), ]
  cg <- data.table(id = trimws(cc$CGGA_ID), OS_time = as.numeric(cc$OS), OS_event = as.numeric(cc[[cens_col]]),
                   age = as.numeric(cc$Age), sex = factor(tolower(trimws(cc$Gender)), levels = c("female", "male")),
                   Grade = toupper(trimws(cc$Grade)),
                   IDH = ifelse(grepl("wild", cc$IDH_mutation_status, ignore.case = TRUE), "wildtype",
                         ifelse(grepl("mut", cc$IDH_mutation_status, ignore.case = TRUE), "mutant", NA)),
                   codel = ifelse(grepl("non", cc[[codel_col]], ignore.case = TRUE), FALSE,
                           ifelse(grepl("codel", cc[[codel_col]], ignore.case = TRUE), TRUE, NA)))
  cex <- read_matrix(CGGA_EXPR_RAW)                        # RSEM, original scale (as script 04)
  colnames(cex) <- trimws(colnames(cex))
  cg <- cg[id %in% colnames(cex) & !is.na(OS_time) & OS_time > 0 & !is.na(OS_event) & !is.na(age) & !is.na(sex)]
  cg$HEATR3 <- as.numeric(cex["HEATR3", cg$id]); cg <- cg[is.finite(HEATR3)]
  cg$H3 <- zs(cg$HEATR3)                                   # z over the whole CGGA grade 2-3 cohort
  ps <- prolif_score(cex, cg$id); cg$prolif <- ps$score
  cg$MKI67z <- if ("MKI67" %in% rownames(cex)) zs(cex["MKI67", cg$id]) else NA_real_
  cg$codel_s <- factor(ifelse(is.na(cg$codel), "unknown", ifelse(cg$codel, "codel", "non-codel")))
  note("CGGA-693 grade 2-3: n = ", nrow(cg), ", deaths = ", sum(cg$OS_event), " (expected 270 / 99); IDH-mutant = ",
       sum(cg$IDH %in% "mutant"), "; proliferation genes: ", paste(ps$genes, collapse = ","))
  note("CGGA: no CDKN2A/B, TERT, EGFR or +7/-10 data; CNS5 grade 2-3 = IDH-mutant tumors")
}
CG23 <- if (!is.null(cg)) cg[IDH %in% "mutant"] else NULL
if (!is.null(CG23)) CG23[, H3 := zs(HEATR3)]

T3 <- rbind(
  data.table(cohort = "TCGA", cox_row("CNS5 grade 2-3, age + sex, strata(1p/19q)", Surv(OS_time, OS_event) ~ H3 + age + sex + strata(codel_s), G23)),
  data.table(cohort = "TCGA", cox_row("CNS5 grade 2-3, age + sex", Surv(OS_time, OS_event) ~ H3 + age + sex, G23)),
  if (!is.null(CG23)) data.table(cohort = "CGGA-693", cox_row("CNS5 grade 2-3, age + sex, strata(1p/19q)", Surv(OS_time, OS_event) ~ H3 + age + sex + strata(codel_s), CG23)),
  if (!is.null(CG23)) data.table(cohort = "CGGA-693", cox_row("CNS5 grade 2-3, age + sex", Surv(OS_time, OS_event) ~ H3 + age + sex, CG23)),
  fill = TRUE)
for (lab in unique(T3$model)) {
  x <- T3[model == lab & !is.na(b)]
  if (nrow(x) == 2) {
    m <- meta_fe(x$b, x$se)
    T3 <- rbind(T3, data.table(cohort = "Pooled (fixed effect)", model = lab, n = sum(x$n), deaths = sum(x$deaths),
                               HR = m$HR, lo = m$lo, hi = m$hi, p = m$p, I2 = m$I2, Q_p = m$Q_p), fill = TRUE)
    note(sprintf("T3 pooled, %s: HR %s, p = %s, I2 = %.0f%%", lab, fhr(m$HR, m$lo, m$hi), fp(m$p), m$I2))
  }
}
fwrite(T3, file.path(OUT, "T3_CGGA_replication_meta.csv"))

## ================================ 6. Fig 4: Kaplan-Meier ==================
km_panel <- function(d, title) {
  ## Style matched to Supplementary Fig. S2: red = high, blue = low, survival in %
  COLS <- c(High = "#D7301F", Low = "#2B6CB0")
  d <- copy(d); d$grp <- factor(ifelse(d$H3 > median(d$H3), "High", "Low"), levels = c("High", "Low"))
  f <- survfit(Surv(OS_time / 365.25, OS_event) ~ grp, data = d)
  lr <- survdiff(Surv(OS_time, OS_event) ~ grp, data = d); p <- 1 - pchisq(lr$chisq, 1)
  s <- summary(f, censored = TRUE)
  df <- data.table(time = s$time, surv = 100 * s$surv, grp = sub("grp=", "", as.character(s$strata)), cens = s$n.censor)
  df <- rbind(data.table(time = 0, surv = 100, grp = c("High", "Low"), cens = 0), df)
  tmax <- max(d$OS_time) / 365.25
  brk <- seq(0, ceiling(tmax / 2.5) * 2.5, by = if (tmax > 10) 5 else 2.5); brk <- brk[brk <= tmax]
  sr <- summary(f, times = brk, extend = TRUE)
  rk <- data.table(time = sr$time, n = sr$n.risk, grp = factor(sub("grp=", "", as.character(sr$strata)), levels = c("Low", "High")))
  km <- ggplot(df, aes(time, surv, colour = grp)) + geom_step(linewidth = 0.6) +
    geom_point(data = df[cens > 0], shape = 3, size = 0.9) +
    scale_colour_manual(values = COLS, breaks = c("High", "Low"),
                        labels = c(High = "High expression", Low = "Low expression"), name = NULL) +
    scale_x_continuous(breaks = brk, limits = c(0, max(brk, tmax))) +
    scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 25)) +
    annotate("text", x = max(brk, tmax), y = 95, hjust = 1, size = 2.7, label = paste0("Log-rank p = ", fp(p))) +
    labs(title = title, x = NULL, y = "Overall survival (%)") +
    theme_classic(base_size = 8) +
    theme(legend.position = "top", legend.justification = "right", legend.margin = margin(0, 0, -6, 0),
          legend.key.width = unit(0.7, "cm"), plot.title = element_text(face = "bold", size = 8.5))
  risk <- ggplot(rk, aes(time, grp, label = n, colour = grp)) + geom_text(size = 2.4, show.legend = FALSE) +
    scale_colour_manual(values = COLS) +
    scale_x_continuous(breaks = brk, limits = c(0, max(brk, tmax))) +
    scale_y_discrete(labels = c(Low = "Low", High = "High")) +
    labs(x = "Years since diagnosis", y = NULL, subtitle = "Number at risk") +
    theme_classic(base_size = 8) +
    theme(axis.line.y = element_blank(), axis.ticks.y = element_blank(), plot.subtitle = element_text(size = 7))
  km / risk + plot_layout(heights = c(4, 1))
}
pan <- list(km_panel(G23, "A  TCGA, CNS5 grade 2-3"),
            km_panel(G23[CNS5 == "Astrocytoma, IDH-mutant, grade 2-3"], "C  TCGA, astrocytoma, IDH-mutant"),
            km_panel(G23[CNS5 == "Oligodendroglioma, IDH-mutant, 1p/19q-codeleted"], "E  TCGA, oligodendroglioma"))
if (!is.null(CG23))
  pan <- c(pan, list(km_panel(CG23, "B  CGGA-693, IDH-mutant"),
                     km_panel(CG23[codel_s == "non-codel"], "D  CGGA-693, IDH-mutant, non-codeleted"),
                     km_panel(CG23[codel_s == "codel"], "F  CGGA-693, IDH-mutant, 1p/19q-codeleted")))
p4 <- if (length(pan) == 6) (pan[[1]] | pan[[4]]) / (pan[[2]] | pan[[5]]) / (pan[[3]] | pan[[6]]) else wrap_plots(pan, ncol = 1)
save_fig(p4, "Fig4_KM_CNS5", 7.5, 11)
save_fig(km_panel(G4L, "TCGA 'grade 2-3' reclassified as CNS5 grade 4"), "FigS_KM_LGG_reclassified_grade4", 3.8, 4)

## ================================ 7. T4 + Fig 5: proliferation ============
note("TCGA proliferation score (whole cohort, as script 04) available for ", sum(is.finite(G23$prolif)), " CNS5 grade 2-3 patients")
COH <- list(TCGA = G23[is.finite(prolif)])
if (!is.null(CG23)) COH$`CGGA-693` <- CG23[is.finite(prolif)]
T4 <- list(); TV <- list(); AV <- list()
for (nm in names(COH)) {
  d <- COH[[nm]]
  rho <- cor.test(d$H3, d$prolif, method = "spearman")
  note(sprintf("T4 %s: HEATR3 vs proliferation Spearman rho = %.2f, p = %s (n = %d)", nm, rho$estimate, fp(rho$p.value), nrow(d)))
  T4[[nm]] <- rbind(
    data.table(cohort = nm, cox_row("base: age + sex, strata(1p/19q)",  Surv(OS_time, OS_event) ~ H3 + age + sex + strata(codel_s), d)),
    data.table(cohort = nm, cox_row("+ MKI67",                           Surv(OS_time, OS_event) ~ H3 + MKI67z + age + sex + strata(codel_s), d)),
    data.table(cohort = nm, cox_row("+ proliferation score",             Surv(OS_time, OS_event) ~ H3 + prolif + age + sex + strata(codel_s), d)),
    data.table(cohort = nm, cox_row("proliferation score (same model)",  Surv(OS_time, OS_event) ~ H3 + prolif + age + sex + strata(codel_s), d, term = "prolif")),
    fill = TRUE)
  for (ex_ in c("none", "prolif")) {
    rhs <- paste(c("H3", "tt(H3)", "age", "tt(age)", "sex", if (ex_ == "prolif") "prolif", "strata(codel_s)"), collapse = " + ")
    f <- tryCatch(coxph(as.formula(paste("Surv(OS_time, OS_event) ~", rhs)), data = d, tt = TT), error = function(e) NULL)
    if (!is.null(f)) TV[[paste(nm, ex_)]] <- data.table(cohort = nm, adjustment = ifelse(ex_ == "prolif", "time-varying + proliferation", "time-varying"), tv_hr(f))
  }
  b0 <- coxph(Surv(OS_time, OS_event) ~ age + sex + prolif + strata(codel_s), data = d)
  b1 <- coxph(Surv(OS_time, OS_event) ~ age + sex + prolif + H3 + strata(codel_s), data = d)
  cc2 <- concordance(b0, b1); dl <- diff(cc2$concordance); se <- sqrt(drop(c(-1, 1) %*% cc2$var %*% c(-1, 1)))
  lrp <- 1 - pchisq(2 * (b1$loglik[2] - b0$loglik[2]), 1)
  AV[[nm]] <- data.table(cohort = nm, C_base = cc2$concordance[1], C_plus_HEATR3 = cc2$concordance[2],
                         delta = dl, lo = dl - 1.96 * se, hi = dl + 1.96 * se, LR_p = lrp)
  note(sprintf("T4 %s added value over age + sex + 1p/19q + proliferation: C %.3f -> %.3f (delta %.3f, %.3f to %.3f); LR p = %s",
               nm, cc2$concordance[1], cc2$concordance[2], dl, dl - 1.96 * se, dl + 1.96 * se, fp(lrp)))
}
T4 <- rbindlist(T4, fill = TRUE); TV <- rbindlist(TV, fill = TRUE); AV <- rbindlist(AV)
for (lab in c("base: age + sex, strata(1p/19q)", "+ MKI67", "+ proliferation score")) {
  x <- T4[model == lab & !is.na(b)]
  if (nrow(x) == 2) { m <- meta_fe(x$b, x$se)
    T4 <- rbind(T4, data.table(cohort = "Pooled (fixed effect)", model = lab, n = sum(x$n), deaths = sum(x$deaths),
                               HR = m$HR, lo = m$lo, hi = m$hi, p = m$p, I2 = m$I2), fill = TRUE) }
}
fwrite(T4, file.path(OUT, "T4_proliferation_adjustment.csv")); fwrite(TV, file.path(OUT, "T4_time_varying_proliferation.csv"))
fwrite(AV, file.path(OUT, "T4_added_value_Cindex.csv"))

f5a <- T4[model %in% c("base: age + sex, strata(1p/19q)", "+ MKI67", "+ proliferation score")]
f5a[, model := factor(model, levels = c("base: age + sex, strata(1p/19q)", "+ MKI67", "+ proliferation score"),
                      labels = c("Age + sex, strata(1p/19q)", "+ MKI67", "+ proliferation score"))]
f5a[, cohort := factor(cohort, levels = rev(c("TCGA", "CGGA-693", "Pooled (fixed effect)")))]
pA <- ggplot(f5a, aes(HR, cohort)) + geom_vline(xintercept = 1, linetype = "dashed", colour = "grey50") +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0) +
  geom_point(aes(shape = cohort == "Pooled (fixed effect)"), size = 2.2) +
  geom_text(aes(label = sprintf("%.2f", HR)), vjust = -1.1, size = 2.5) +
  scale_shape_manual(values = c(`TRUE` = 18, `FALSE` = 16), guide = "none") +
  scale_x_log10() + facet_wrap(~ model, nrow = 1) +
  labs(title = "A  HEATR3 in CNS5 grade 2-3 glioma, before and after adjustment for proliferation",
       x = "HR per 1 SD higher HEATR3 (log scale)", y = NULL) +
  theme_classic(base_size = 8.5) + theme(strip.background = element_blank(), plot.title = element_text(face = "bold"))
pB <- ggplot(TV, aes(factor(year), HR, shape = cohort)) + geom_hline(yintercept = 1, linetype = "dashed", colour = "grey50") +
  geom_pointrange(aes(ymin = lo, ymax = hi), position = position_dodge(width = 0.5), size = 0.3) +
  scale_y_log10() + facet_wrap(~ adjustment) +
  scale_shape_manual(values = c(TCGA = 17, `CGGA-693` = 1), name = NULL) +
  labs(title = "B  Time-specific HR, without and with adjustment for proliferation", x = "Years of follow-up",
       y = "HR per 1 SD higher HEATR3 (log scale)") +
  theme_classic(base_size = 8.5) + theme(strip.background = element_blank(), legend.position = "top",
                                         plot.title = element_text(face = "bold"))
save_fig(pA / pB, "Fig5_HEATR3_proliferation_CNS5", 7, 6.5)

## ================================ 8. TS: LGG-derived CNS5 grade 4 =========
TS <- rbind(
  cox_row("LGG-derived CNS5 grade 4, age + sex", Surv(OS_time, OS_event) ~ H3 + age + sex, G4L),
  cox_row("Glioblastoma, IDH-wildtype (molecular) only", Surv(OS_time, OS_event) ~ H3 + age + sex, G4L[CNS5 == "Glioblastoma, IDH-wildtype"]),
  cox_row("Astrocytoma, IDH-mutant, CNS WHO grade 4 only", Surv(OS_time, OS_event) ~ H3 + age + sex, G4L[CNS5 == "Astrocytoma, IDH-mutant, CNS WHO grade 4"]),
  fill = TRUE)
fwrite(TS, file.path(OUT, "TS_LGG_derived_grade4.csv"))

## ================================ 9. T5: genome-wide ranking ==============
if (RUN_RANKING) {
  ids <- G23$patient[G23$patient %in% colnames(lex)]; dR <- G23[match(ids, patient)]
  X <- lex[, ids, drop = FALSE]
  X <- X[apply(X, 1, function(v) all(is.finite(v)) && sd(v) > 0 && mean(v > min(v)) > 0.2), , drop = FALSE]
  note("T5 ranking: ", nrow(X), " expressed genes in ", length(ids), " CNS5 grade 2-3 patients (this takes a few minutes)")
  zv <- vapply(seq_len(nrow(X)), function(i) {
    dR$x <- zs(X[i, ])
    m <- tryCatch(coxph(Surv(OS_time, OS_event) ~ x + age + sex + strata(codel_s), data = dR), error = function(e) NULL)
    if (is.null(m)) NA_real_ else summary(m)$coefficients["x", "z"]
  }, numeric(1))
  R5 <- data.table(gene = rownames(X), z = zv)[!is.na(z)][order(-abs(z))]
  R5[, rank_abs := seq_len(.N)]; R5[, percentile := 100 * (1 - (rank_abs - 1) / .N)]
  h <- R5[gene == "HEATR3"]
  if (nrow(h)) note(sprintf("T5 HEATR3 rank by |z| (Xena expression): %d of %d genes (top %.1f%%), z = %.2f",
                            h$rank_abs, nrow(R5), 100 * h$rank_abs / nrow(R5), h$z))
  fwrite(R5, file.path(OUT, "T5_genome_wide_ranking_CNS5_grade2-3.csv"))
}

## ================================ 10. Summary =============================
fmt <- function(x) x[, .(model, n, deaths, HR_CI = ifelse(is.na(HR), "NA", fhr(HR, lo, hi)), p = fp(p))]
writeLines(c(LOG, "",
             "== T1 (adjusted) ==", capture.output(print(T1[model == "adjusted", .(cohort, gene, n, deaths, HR_CI = fhr(HR, lo, hi), p = fp(p), FDR = fp(FDR))], row.names = FALSE)),
             "", "== T1 interaction ==", capture.output(print(int, row.names = FALSE)),
             "", "== T2 ==", capture.output(print(fmt(T2), row.names = FALSE)),
             "", "== T3 ==", capture.output(print(T3[, .(cohort, model, n, deaths, HR_CI = fhr(HR, lo, hi), p = fp(p))], row.names = FALSE)),
             "", "== T4 ==", capture.output(print(T4[, .(cohort, model, n, deaths, HR_CI = fhr(HR, lo, hi), p = fp(p))], row.names = FALSE)),
             "", "== T4 time-varying ==", capture.output(print(TV, row.names = FALSE)),
             "", "== T4 added value ==", capture.output(print(AV, row.names = FALSE)),
             "", "== TS LGG-derived grade 4 ==", capture.output(print(fmt(TS), row.names = FALSE))),
           file.path(OUT, "SUMMARY_CNS5_full.txt"))
fwrite(lgg[, .(patient, OS_time, OS_event, age, sex, HEATR3, H3_whole_cohort = H3, IDH, IDH1_file, codel, TERTp, chr710, EGFRamp,
               CDKN2Ahd, CNS5, set, Histology, Grade)], file.path(OUT, "TCGA_grade2-3_CNS5_patient_table.csv"))
note("Done. All outputs in ", OUT)
