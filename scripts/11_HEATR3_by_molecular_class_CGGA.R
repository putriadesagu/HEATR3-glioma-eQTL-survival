## 11_HEATR3_by_molecular_class_CGGA.R
## Replication of the finding that HEATR3 expression tracks molecular glioma class.
## TCGA (from script 10 output) and CGGA-693 primary gliomas of all grades (2-4).
##
## CGGA molecular groups (IDH + 1p/19q + WHO grade; no TERT/EGFR/+7-10/CDKN2A data):
##   Oligodendroglioma, IDH-mutant, 1p/19q-codeleted
##   Astrocytoma, IDH-mutant (grade 2-3)        Astrocytoma, IDH-mutant (grade 4)
##   IDH-wildtype, grade 4 (glioblastoma)        IDH-wildtype, grade 2-3
## Outputs (results_cns5): table, pairwise tests, proliferation correlation, two-panel figure.

suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })

BASE <- "D:/RESIDENSI/Thesis-PPDS/R"
OUT  <- file.path(BASE, "results_cns5"); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
find_input <- function(name) {
  hits <- list.files(BASE, recursive = TRUE, full.names = TRUE); hits <- hits[basename(hits) == name]
  if (length(hits)) hits[1] else file.path(BASE, name)
}
CGGA_CLIN_RAW <- find_input("CGGA.mRNAseq_693_clinical.20200506.txt")
CGGA_EXPR_RAW <- find_input("CGGA.mRNAseq_693.RSEM-genes.20200506.txt")
TCGA_TABLE    <- file.path(OUT, "TCGA_grade2-3_CNS5_patient_table.csv")     # written by script 10
for (f in c(CGGA_CLIN_RAW, CGGA_EXPR_RAW, TCGA_TABLE)) if (!file.exists(f)) stop("Input not found: ", f)
PROLIF <- c("MKI67", "TOP2A", "CCNB1", "CDK1", "BUB1", "PCNA", "MCM2", "AURKA", "CCNA2", "TPX2")
DPI <- 600

LOG <- character(); note <- function(...) { s <- paste0(...); message(s); LOG <<- c(LOG, s) }
fp  <- function(p) ifelse(is.na(p), "NA", ifelse(p < 0.001, formatC(p, format = "e", digits = 2), sprintf("%.3f", p)))
zs  <- function(x) as.numeric(scale(x))

## ================================ CGGA ======================================
cc <- as.data.frame(fread(CGGA_CLIN_RAW, check.names = FALSE)); names(cc) <- make.names(names(cc))
codel_col <- grep("1p19q", names(cc), value = TRUE)[1]
g <- toupper(gsub("WHO ", "", trimws(cc$Grade)))
g <- ifelse(g %in% c("II", "2"), "II", ifelse(g %in% c("III", "3"), "III", ifelse(g %in% c("IV", "4"), "IV", NA)))
cg <- data.table(id = trimws(cc$CGGA_ID), type = tolower(trimws(cc$PRS_type)), grade = g,
                 IDH = ifelse(grepl("wild", cc$IDH_mutation_status, ignore.case = TRUE), "wildtype",
                       ifelse(grepl("mut", cc$IDH_mutation_status, ignore.case = TRUE), "mutant", NA)),
                 codel = ifelse(grepl("non", cc[[codel_col]], ignore.case = TRUE), FALSE,
                         ifelse(grepl("codel", cc[[codel_col]], ignore.case = TRUE), TRUE, NA)))
cg <- cg[type == "primary" & !is.na(grade)]
ex <- fread(CGGA_EXPR_RAW, data.table = FALSE, check.names = FALSE)
sym <- toupper(trimws(ex[[1]])); m <- as.matrix(ex[, -1]); storage.mode(m) <- "numeric"; rownames(m) <- sym
colnames(m) <- trimws(colnames(m)); m <- m[!duplicated(sym), , drop = FALSE]
cg <- cg[id %in% colnames(m)]
cg$HEATR3 <- as.numeric(m["HEATR3", cg$id])
cg$H3 <- zs(log2(cg$HEATR3 + 1))                     # z over all CGGA primary gliomas (log2 scale for display)
pg <- intersect(PROLIF, rownames(m))
cg$prolif <- zs(colMeans(t(scale(t(log2(m[pg, cg$id, drop = FALSE] + 1))))))
cg$group <- with(cg,
  ifelse(IDH %in% "mutant" & codel %in% TRUE, "Oligodendroglioma, IDH-mutant, 1p/19q-codeleted",
  ifelse(IDH %in% "mutant" & grade %in% c("II", "III") & codel %in% FALSE, "Astrocytoma, IDH-mutant, grade 2-3",
  ifelse(IDH %in% "mutant" & grade == "IV" & !(codel %in% TRUE), "Astrocytoma, IDH-mutant, grade 4",
  ifelse(IDH %in% "wildtype" & grade == "IV", "IDH-wildtype, grade 4 (glioblastoma)",
  ifelse(IDH %in% "wildtype", "IDH-wildtype, grade 2-3", NA))))))
note("CGGA-693 primary gliomas with HEATR3: n = ", nrow(cg), "; grade II/III/IV = ",
     paste(table(factor(cg$grade, levels = c("II", "III", "IV"))), collapse = "/"),
     "; assigned to a molecular group: ", sum(!is.na(cg$group)))

## ================================ TCGA (script 10 output) ==================
tc <- fread(TCGA_TABLE)
tc <- tc[!CNS5 %in% c("IDH unknown")]
tc$H3 <- tc$H3_whole_cohort

## ================================ tests =====================================
summarise <- function(d, cohort) {
  d <- d[!is.na(group)]
  s <- d[, .(n = .N, median_z = median(H3), q1 = quantile(H3, 0.25), q3 = quantile(H3, 0.75), mean_z = mean(H3)), by = group][order(-median_z)]
  kw <- kruskal.test(H3 ~ factor(group), data = d)
  pw <- pairwise.wilcox.test(d$H3, d$group, p.adjust.method = "BH", exact = FALSE)
  pwd <- as.data.table(as.table(pw$p.value))[!is.na(N)]; setnames(pwd, c("group_1", "group_2", "p_BH"))
  note(cohort, ": Kruskal-Wallis p = ", fp(kw$p.value), " across ", nrow(s), " groups")
  for (i in seq_len(nrow(s))) note(sprintf("  %s: n = %d, median z = %.2f (IQR %.2f to %.2f)", s$group[i], s$n[i], s$median_z[i], s$q1[i], s$q3[i]))
  list(summary = cbind(cohort = cohort, s), pairwise = cbind(cohort = cohort, pwd), kw = kw$p.value)
}
tc$group <- tc$CNS5
RT <- summarise(tc, "TCGA grade 2-3 (CNS5 groups)")
RC <- summarise(cg, "CGGA-693 primary, grades 2-4")

## key contrasts in CGGA, mirroring TCGA
w1 <- wilcox.test(H3 ~ (IDH == "wildtype"), data = cg[!is.na(IDH)])
w2 <- wilcox.test(H3 ~ codel, data = cg[IDH %in% "mutant" & !is.na(codel)])
note("CGGA IDH-wildtype vs IDH-mutant: median z ", sprintf("%.2f vs %.2f", median(cg[IDH %in% "wildtype"]$H3), median(cg[IDH %in% "mutant"]$H3)),
     ", Wilcoxon p = ", fp(w1$p.value))
note("CGGA IDH-mutant codeleted vs non-codeleted: median z ", sprintf("%.2f vs %.2f", median(cg[IDH %in% "mutant" & codel %in% TRUE]$H3),
     median(cg[IDH %in% "mutant" & codel %in% FALSE]$H3)), ", Wilcoxon p = ", fp(w2$p.value))
gr <- cor.test(cg$H3, as.numeric(factor(cg$grade, levels = c("II", "III", "IV"))), method = "spearman", exact = FALSE)
note(sprintf("CGGA HEATR3 vs WHO grade (II < III < IV): Spearman rho = %.2f, p = %s", gr$estimate, fp(gr$p.value)))
for (gg in c("mutant", "wildtype")) {
  dd <- cg[IDH %in% gg]; r <- cor.test(dd$H3, as.numeric(factor(dd$grade, levels = c("II", "III", "IV"))), method = "spearman", exact = FALSE)
  note(sprintf("  within IDH-%s: rho = %.2f, p = %s (n = %d)", gg, r$estimate, fp(r$p.value), nrow(dd)))
}
pr <- cor.test(cg$H3, cg$prolif, method = "spearman", exact = FALSE)
note(sprintf("CGGA all primary gliomas: HEATR3 vs proliferation rho = %.2f, p = %s (n = %d)", pr$estimate, fp(pr$p.value), nrow(cg)))

fwrite(rbind(RT$summary, RC$summary), file.path(OUT, "T6_HEATR3_by_molecular_class_TCGA_CGGA.csv"))
fwrite(rbind(RT$pairwise, RC$pairwise), file.path(OUT, "T6_HEATR3_pairwise_Wilcoxon_BH.csv"))

## ================================ figure ====================================
panel <- function(d, title, kwp, xlab) {
  d <- d[!is.na(group)]
  lev <- d[, .(m = median(H3)), by = group][order(m)]$group
  ggplot(d, aes(x = factor(group, levels = lev), y = H3)) +
    geom_boxplot(outlier.shape = NA, fill = "grey90", width = 0.6) +
    geom_jitter(width = 0.15, size = 0.5, alpha = 0.45) + coord_flip() +
    labs(title = title, x = NULL, y = xlab, caption = paste0("Kruskal-Wallis p = ", fp(kwp))) +
    theme_classic(base_size = 8.5) + theme(plot.title = element_text(face = "bold"))
}
p <- panel(tc, "A  TCGA histological grade 2-3, CNS5 groups", RT$kw, "HEATR3 expression (z-score)") /
     panel(cg, "B  CGGA-693 primary gliomas, grades 2-4", RC$kw, "HEATR3 expression (z-score, log2 scale)")
ggsave(file.path(OUT, "Fig3_HEATR3_by_class_TCGA_CGGA.tiff"), p, width = 6.5, height = 6, dpi = DPI, compression = "lzw")
pdf_path <- file.path(OUT, "Fig3_HEATR3_by_class_TCGA_CGGA.pdf"); if (file.exists(pdf_path)) file.remove(pdf_path)
ggsave(pdf_path, p, width = 6.5, height = 6, device = grDevices::pdf)

writeLines(c(LOG, "", "== pairwise (BH) ==", capture.output(print(rbind(RT$pairwise, RC$pairwise), row.names = FALSE))),
           file.path(OUT, "SUMMARY_HEATR3_by_class.txt"))
note("Done. Files in ", OUT)
