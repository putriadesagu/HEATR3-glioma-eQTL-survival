## 08_grade4_IDH_FigS3_TableS3.R
## Forest plot (Figure S3) and supplementary table (Table S3) for the
## grade 4 IDH sensitivity analyses, from the output of script 07.
## Packages: data.table, ggplot2, patchwork (figure); officer, flextable (Word table)

suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(patchwork)
})

BASE <- "D:/RESIDENSI/Thesis-PPDS/R"
OUT  <- file.path(BASE, "results_final")
r <- fread(file.path(OUT, "Grade4_HEATR3_IDH_sensitivity.csv"))

## ---- labels (same order as models A-E in script 07) -----------------------
r[, label := c("All patients, age + sex",
               "Known IDH, age + sex",
               "Known IDH, + IDH (covariate)",
               "Known IDH, stratified by IDH",
               "IDH-wildtype only, age + sex")]
r[, label := factor(label, levels = rev(label))]
r[, hr_txt := sprintf("%.2f (%.2f\u2013%.2f)", HR, lower, upper)]
r[, n_txt  := paste0(n, " / ", deaths)]

## ---- Figure S3: forest plot ------------------------------------------------
p_forest <- ggplot(r, aes(x = HR, y = label)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey50", linewidth = 0.4) +
  geom_errorbarh(aes(xmin = lower, xmax = upper), height = 0, linewidth = 0.5) +
  geom_point(shape = 15, size = 2.4) +
  scale_x_log10(limits = c(0.70, 1.40), breaks = c(0.70, 0.85, 1.00, 1.20, 1.40),
                labels = c("0.70", "0.85", "1.00", "1.20", "1.40")) +
  labs(x = "HR per 1 SD higher HEATR3 expression (log scale)", y = NULL) +
  theme_classic(base_size = 9) +
  theme(axis.text.y = element_text(colour = "black"),
        axis.text.x = element_text(colour = "black"))

txt_col <- function(col, title) {
  ggplot(r, aes(x = 0, y = label, label = .data[[col]])) +
    geom_text(size = 2.9, hjust = 0) +
    scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
    labs(title = title, x = NULL, y = NULL) +
    theme_void(base_size = 9) +
    theme(plot.title = element_text(face = "bold", size = 8.5, hjust = 0))
}
p <- p_forest + txt_col("hr_txt", "HR (95% CI)") + txt_col("n_txt", "n / deaths") +
  plot_layout(widths = c(3, 1.2, 0.8))

ggsave(file.path(OUT, "FigureS3_grade4_IDH_sensitivity.tiff"), p,
       width = 6.5, height = 2.4, dpi = 600, compression = "lzw")
pdf_path <- file.path(OUT, "FigureS3_grade4_IDH_sensitivity.pdf")
if (file.exists(pdf_path)) file.remove(pdf_path)
ggsave(pdf_path, p, width = 6.5, height = 2.4, device = grDevices::pdf)

## ---- Table S3: Word table --------------------------------------------------
if (requireNamespace("flextable", quietly = TRUE) && requireNamespace("officer", quietly = TRUE)) {
  library(flextable); library(officer)
  tab <- data.frame(
    Model  = c("All patients, age + sex (as Table 1)",
               "Known IDH, age + sex",
               "Known IDH, age + sex + IDH (covariate)",
               "Known IDH, age + sex, stratified by IDH",
               "IDH-wildtype only, age + sex"),
    n      = r$n,
    Deaths = r$deaths,
    `HR per 1 SD (95% CI)` = sprintf("%.2f (%.2f\u2013%.2f)", r$HR, r$lower, r$upper),
    p      = sprintf("%.3f", r$p),
    check.names = FALSE)
  ft <- flextable(tab) |>
    font(fontname = "Times New Roman", part = "all") |>
    fontsize(size = 10, part = "all") |>
    bold(part = "header") |>
    border_remove() |>
    hline_top(border = fp_border(width = 0.75), part = "header") |>
    hline_bottom(border = fp_border(width = 0.75), part = "header") |>
    hline_bottom(border = fp_border(width = 0.75), part = "body") |>
    align(j = 2:5, align = "center", part = "all") |>
    width(j = 1:5, width = c(2.8, 0.5, 0.6, 1.6, 0.6)) |>
    add_footer_lines(paste(
      "IDH status was taken from the TCGA pan-glioma molecular classification (Ceccarelli et al., 2016)",
      "and was known for 241 of 257 patients (18 IDH-mutant, 10 deaths; 223 IDH-wildtype, 194 deaths).",
      "HEATR3 expression was log2(x + 1)-transformed and standardized within the cohort, as in Table 1.",
      "HR, hazard ratio; CI, confidence interval; SD, standard deviation; TCGA, The Cancer Genome Atlas.")) |>
    fontsize(size = 9, part = "footer")
  doc <- read_docx() |>
    body_add_fpar(fpar(ftext("Supplementary Table S3. ", fp_text(bold = TRUE, font.family = "Times New Roman")),
                       ftext("HEATR3 expression and overall survival in TCGA grade 4 glioma: sensitivity analyses for IDH status.",
                             fp_text(font.family = "Times New Roman")))) |>
    body_add_flextable(ft)
  print(doc, target = file.path(OUT, "Supplementary_Table_S3_grade4_IDH.docx"))
} else {
  message("Install flextable and officer for the Word table: install.packages(c('flextable', 'officer'))")
}
message("Done. Files in ", OUT)
