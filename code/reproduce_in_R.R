# Statistical analyses of the systematic review "Systematic review and meta-analysis of artificial intelligence pain and
# nociception assessment accuracy by clinical task".
# Run from this folder:  Rscript reproduce_in_R.R
# (1) Random-effects meta-analysis of the one comparison that met the threshold for meta-analysis: T3, AUROC against standardised
#     noxious stimulation under anaesthesia (5 independent cohorts with an admissible variance). Logit AUROC, REML tau^2,
#     Knapp-Hartung CI, prediction interval with t(k - 2) df (pi.type = "Riley"); DerSimonian-Laird comparison; sensitivity analyses.
# (2) Table 3: median and range of reported AUROC per stratum and reference standard, one result per independent cohort
#     (cohort_representative = TRUE); the version with all 59 results is printed for comparison.
# (3) CLAIM 2024 completeness: median, interquartile range and range (175 fully appraised studies).
# The inputs are exported without change from Supplementary Data 1 (Supplementary_Data_1_analysis_dataset.xlsx).
if (!requireNamespace("metafor", quietly = TRUE)) install.packages("metafor", repos = "https://cloud.r-project.org")
suppressPackageStartupMessages(library(metafor))
sink("R_results.txt", split = TRUE)
cat("R version:", R.version.string, "\n")
cat("metafor version:", as.character(packageVersion("metafor")), "\n\n")
lg <- function(p) log(p / (1 - p))
v_ci <- function(lo, hi) ((lg(hi) - lg(lo)) / (2 * qnorm(0.975)))^2   # variance of the logit AUROC from a reported 95% CI

# ---------- (1) T3 meta-analysis ----------
d <- read.csv("input_T3_synthesis_members.csv", fileEncoding = "UTF-8", stringsAsFactors = FALSE)
for (b in c("rule28D_inherited", "cluster_naive_CI", "independent_test_patients_below_30")) d[[b]] <- toupper(as.character(d[[b]])) == "TRUE"
stopifnot(nrow(d) == 5, length(unique(d$cluster_id)) == 5)
fit <- rma(yi = yi, vi = vi, data = d, method = "REML", test = "knha")
pr <- predict(fit, transf = plogis, pi.type = "Riley")   # prediction interval with t(k - 2) df, as registered
pr_default <- predict(fit, transf = plogis)              # metafor default for test = "knha": t(k - 1) df, shown for comparison
fit_dl <- rma(yi = yi, vi = vi, data = d, method = "DL")
pr_dl <- predict(fit_dl, transf = plogis)
sens_row <- function(name, y, v) {
  f <- rma(yi = y, vi = v, method = "REML", test = "knha", control = list(maxiter = 1000)); p <- predict(f, transf = plogis, pi.type = "Riley")
  data.frame(analysis = name, k = f$k, AUROC = p$pred, ci_low = p$ci.lb, ci_high = p$ci.ub, pi_low = p$pi.lb, pi_high = p$pi.ub,
             tau2_logit = f$tau2, I2_pct = f$I2, Q = f$QE, Q_df = f$k - 1, Q_p = f$QEp)
}
res1 <- rbind(
  sens_row("Primary synthesis (REML + Knapp-Hartung)", d$yi, d$vi),
  data.frame(analysis = "Comparison: DerSimonian-Laird (z-based)", k = fit_dl$k, AUROC = pr_dl$pred, ci_low = pr_dl$ci.lb, ci_high = pr_dl$ci.ub,
             pi_low = pr_dl$pi.lb, pi_high = pr_dl$pi.ub, tau2_logit = fit_dl$tau2, I2_pct = fit_dl$I2, Q = fit_dl$QE, Q_df = fit_dl$k - 1, Q_p = fit_dl$QEp))
cat("== (1) T3 meta-analysis, AUROC against standardised noxious stimulation (k = 5) ==\n")
print(fit)
cat(sprintf("Prediction interval, metafor default (t, k - 1 df): %.4f-%.4f\n", pr_default$pi.lb, pr_default$pi.ub))
# Sensitivity analyses that remove members (four or three cohorts; exploratory under the five-cohort rule):
# (d)  the result selected by rule 28D removed;
# (f)  the intervals flagged as cluster-naive removed (computed over repeated events of the same patients without adjustment);
# (i2) the cohort with fewer than 30 independent test patients removed.
sf <- d[!d$cluster_naive_CI, ]
stopifnot(identical(sort(sf$group_id), sort(d$group_id[d$estimation_unit == "PATIENT"])))   # the flagged intervals are those of the two results over repeated events
res_s <- rbind(sens_row("Sensitivity (d): rule-28D member removed", d$yi[!d$rule28D_inherited], d$vi[!d$rule28D_inherited]),
               sens_row("Sensitivity (f): cluster-naive intervals removed", sf$yi, sf$vi),
               sens_row("Sensitivity (i2): fewer than 30 independent test patients removed", d$yi[!d$independent_test_patients_below_30], d$vi[!d$independent_test_patients_below_30]))
stopifnot(identical(as.integer(res_s$k), c(4L, 3L, 4L)))
# Results outside the primary selection (input_T3_additional_results.csv): the second test set of Bergeron 2022, a re-analysis of the
# Renaud-Roy 2019 cohort that selection directly by cohort would keep for that cohort; Norbeck 2025, not eligible because its value
# differs between the text and the table of the report (table value and its reported interval).
add <- read.csv("input_T3_additional_results.csv", fileEncoding = "UTF-8", stringsAsFactors = FALSE)
stopifnot(nrow(add) == 2)
b <- add[add$in_place_of != "", ]; n6 <- add[add$in_place_of == "", ]
stopifnot(nrow(b) == 1, nrow(n6) == 1, b$in_place_of %in% d$group_id, b$cluster_id == d$cluster_id[d$group_id == b$in_place_of])
yb <- d$yi; vb <- d$vi; i <- which(d$group_id == b$in_place_of); yb[i] <- lg(b$auroc_reported); vb[i] <- v_ci(b$ci_low_reported, b$ci_high_reported)
res_s <- rbind(res_s,
               sens_row(sprintf("Selection by cohort: %s (AUROC %.2f) in place of %s", b$study_label, b$auroc_reported, d$study_label[i]), yb, vb),
               sens_row(sprintf("%s added (AUROC %.2f; value differs between text and table)", n6$study_label, n6$auroc_reported),
                        c(d$yi, lg(n6$auroc_reported)), c(d$vi, v_ci(n6$ci_low_reported, n6$ci_high_reported))))
# Results of the same cohorts that were not used (input_T3_synthesis_candidates.csv = sheet T3_synthesis_candidates): every AUROC that the
# five reports give for the index in the whole test population (other stimuli; post-stimulus value or change from the pre-stimulus value).
cand <- read.csv("input_T3_synthesis_candidates.csv", fileEncoding = "UTF-8", stringsAsFactors = FALSE)
cand$used <- toupper(as.character(cand$used_in_synthesis)) == "TRUE"
stopifnot(nrow(cand) == 14, sum(cand$used) == 5)
u <- cand[cand$used, ]; u <- u[match(d$group_id, u$group_id), ]
stopifnot(!any(is.na(u$group_id)), all(abs(u$yi_logit - d$yi) < 1e-9), all(abs(u$vi_logit - d$vi) < 1e-9))
# post-stimulus value for every cohort: a result that used the change from the pre-stimulus value is replaced by the post-stimulus value of the same stimulus
yp <- d$yi; vp <- d$vi
for (j in seq_len(nrow(u))) if (startsWith(u$index_value[j], "change")) {
  a <- cand[cand$group_id == u$group_id[j] & startsWith(cand$index_value, "post-stimulus") & cand$stimulus_contrast == u$stimulus_contrast[j], ][1, ]
  yp[j] <- a$yi_logit; vp[j] <- a$vi_logit
}
res_s <- rbind(res_s, sens_row("Post-stimulus value for every cohort", yp, vp))
# the qNOX cohort (Kong 2025) reported four stimuli and designated none as its main result: the post-stimulus value of each other stimulus
kong <- "R15-000973-001"
alt <- cand[cand$group_id == kong & !cand$used & cand$index_value == "post-stimulus value", ]
stopifnot(nrow(alt) == 3)
for (j in seq_len(nrow(alt))) {
  yk <- d$yi; vk <- d$vi; yk[d$group_id == kong] <- alt$yi_logit[j]; vk[d$group_id == kong] <- alt$vi_logit[j]
  res_s <- rbind(res_s, sens_row(sprintf("qNOX cohort: %s (AUROC %.2f)", alt$stimulus_contrast[j], alt$auroc_reported[j]), yk, vk))
}
res1 <- rbind(res1, res_s)
print(format(res1, digits = 4), row.names = FALSE)
# all combinations of one reported result per cohort
cand$no <- seq_len(nrow(cand)); grp <- unique(cand$group_id)
n_c <- sapply(grp, function(g) sum(cand$group_id == g))
grid <- expand.grid(lapply(n_c, seq_len))
stopifnot(nrow(grid) == 32)
comb <- NULL
for (r in seq_len(nrow(grid))) {
  y <- numeric(length(grp)); v <- numeric(length(grp)); lab <- character(length(grp))
  for (j in seq_along(grp)) {
    cj <- cand[cand$group_id == grp[j], ][grid[r, j], ]
    y[j] <- cj$yi_logit; v[j] <- cj$vi_logit; lab[j] <- sprintf("%s [%d] %.2f", cj$study_label, cj$no, cj$auroc_reported)
  }
  f <- rma(yi = y, vi = v, method = "REML", test = "knha", control = list(maxiter = 1000)); p <- predict(f, transf = plogis, pi.type = "Riley")
  comb <- rbind(comb, data.frame(results = paste(lab, collapse = "; "), k = f$k, AUROC = p$pred, ci_low = p$ci.lb, ci_high = p$ci.ub,
                                 pi_low = p$pi.lb, pi_high = p$pi.ub, tau2_logit = f$tau2, I2_pct = f$I2))
}
write.csv(comb, "R_T3_alternative_results_all_combinations.csv", row.names = FALSE)
cat(sprintf("\nAll %d combinations of one reported result per cohort: pooled AUROC %.4f-%.4f; lower CI limit %.4f-%.4f; lower prediction limit %.4f-%.4f; I2 %.1f-%.1f%%\n",
            nrow(comb), min(comb$AUROC), max(comb$AUROC), min(comb$ci_low), max(comb$ci_low), min(comb$pi_low), max(comb$pi_low), min(comb$I2_pct), max(comb$I2_pct)))
write.csv(res1, "R_T3_synthesis_results.csv", row.names = FALSE)
# Forest plot. The prediction interval is drawn from pr (t, k - 2 df, as in the results table) rather than by addpred = TRUE.
pdf("R_forest_T3_synthesis.pdf", width = 7, height = 4.0)
fp <- forest(fit, transf = plogis, slab = d$study_label, refline = 0.5, addpred = FALSE,
             xlab = "AUROC (pooled on the logit scale; REML, Knapp-Hartung)", header = c("Study", "AUROC [95% CI]"))
al <- if (!is.null(fp$alim)) fp$alim else c(0, 1)
segments(max(pr$pi.lb, al[1]), -1, pr$ci.lb, -1, lty = "dotted"); segments(pr$ci.ub, -1, min(pr$pi.ub, al[2]), -1, lty = "dotted")
mtext(sprintf("Dotted line: 95%% prediction interval (t, k - 2 df) %.3f-%.3f", pr$pi.lb, pr$pi.ub), side = 1, line = 4, cex = 0.75)
dev.off()
cat(sprintf("Forest plot prediction interval (t, k - 2 df): %.4f-%.4f\n", pr$pi.lb, pr$pi.ub))

# ---------- (2) Table 3 ----------
a_all <- read.csv("input_table3_auroc_rows.csv", fileEncoding = "UTF-8", stringsAsFactors = FALSE)
a_all$cohort_representative <- toupper(as.character(a_all$cohort_representative)) == "TRUE"
stopifnot(nrow(a_all) == 59, sum(a_all$cohort_representative) == 54)
summarise_cells <- function(a) {
  key <- paste(a$stratum, a$reference, sep = " | ")
  do.call(rbind, lapply(split(a, key), function(x) data.frame(
    stratum = x$stratum[1], reference = x$reference[1], studies = length(unique(x$record_id)), cohorts = length(unique(x$cluster_id)),
    median = median(x$auroc), min = min(x$auroc), max = max(x$auroc))))
}
a <- a_all[a_all$cohort_representative, ]
stopifnot(all(tapply(a$cluster_id, paste(a$stratum, a$reference), function(z) !any(duplicated(z)))))
t3 <- summarise_cells(a)
t3_all <- summarise_cells(a_all)
pub <- read.csv("table3_as_published.csv", fileEncoding = "UTF-8", stringsAsFactors = FALSE)
m <- merge(t3, pub, by = c("stratum", "reference"), suffixes = c("_R", "_pub"))
m$identical <- with(m, studies_R == studies_pub & cohorts_R == cohorts_pub & abs(median_R - median_pub) < 1e-4 & abs(min_R - min_pub) < 1e-4 & abs(max_R - max_pub) < 1e-4)   # published values to four decimals
cat("\n== (2) Table 3: AUROC by stratum and reference standard ==\n")
print(t3[order(t3$stratum, -t3$studies), ], row.names = FALSE)
cat("Cells:", nrow(t3), " in the published table:", nrow(pub), " identical:", sum(m$identical), "\n")
write.csv(t3, "R_table3_auroc_by_stratum_reference.csv", row.names = FALSE)   # unrounded; the published table rounds to two decimals
cat("\nFor comparison, all 59 results (a cohort may contribute at more than one threshold within a cell):\n")
print(t3_all[order(t3_all$stratum, -t3_all$studies), ], row.names = FALSE)

# ---------- (3) CLAIM 2024 completeness ----------
cc <- read.csv("input_claim_completeness_175.csv", fileEncoding = "UTF-8", stringsAsFactors = FALSE)
v <- 100 * cc$claim_completeness
cat("\n== (3) CLAIM 2024 completeness (n =", length(v), ") ==\n")
cat(sprintf("median %.1f%%; IQR %.1f-%.1f%% (quantile type 6); range %.1f-%.1f%%\n", median(v), quantile(v, 0.25, type = 6), quantile(v, 0.75, type = 6), min(v), max(v)))
cat("\nSession info:\n"); print(sessionInfo())
sink()
