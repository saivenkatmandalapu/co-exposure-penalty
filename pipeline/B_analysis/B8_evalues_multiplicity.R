# E-values and multiple-testing adjustment.

source("pipeline/R/00_config.R"); source("pipeline/R/00_functions.R")
rt <- function(f) fread(file.path(OUT_TAB, paste0(f, ".csv")))
jn <- function(s) fromJSON(file.path(OUT_NUM, paste0(s, ".json")))
t3 <- rt("table3_ccei_within_cbsa")[model == "M4" & term == "poc"]
t4 <- rt("table4_joint_hotspot")[model == "logistic" & term == "poc"]
sd_ccei <- jn("B1_descriptives")$ccei_sd$value
h5b <- rt("table5B_holc_sequential")[model == "M4"]
h5c <- rt("table5C_holc_risk_ratio")[model == "M4"]

ev <- data.table(
  comparison = c("POC -> CCEI (M4, per SD of % people of colour)",
                 "HOLC D vs A -> joint hotspot (M4, Poisson RR)",
                 "HOLC D vs A -> joint hotspot (M4, OR with sqrt conversion)"),
  rr = c(smd_to_rr(t3$est / sd_ccei), h5c$RR, or_to_rr(h5b$OR, TRUE)),
  rr_bound = c(smd_to_rr(t3$lo / sd_ccei), h5c$RR_lo, or_to_rr(h5b$OR_lo, TRUE)))
ev[, `:=`(evalue = evalue_rr(rr), evalue_ci = ifelse(rr_bound > 1, evalue_rr(rr_bound), 1))]
write_tab(ev, "tableS4_evalues")
num("evalue_poc", ev$evalue[1], 2); num("evalue_poc_ci", ev$evalue_ci[1], 2)
num("evalue_holc", ev$evalue[2], 2); num("evalue_holc_ci", ev$evalue_ci[2], 2)
num("evalue_holc_orsqrt", ev$evalue[3], 2)

pb <- function(x, null = 0, side = "two") { x <- x[is.finite(x)]; B <- length(x)
  if (side == "greater") (1 + sum(x <= null)) / (B + 1) else min(1, 2 * (1 + min(sum(x <= null), sum(x >= null))) / (B + 1)) }
b4 <- readRDS(file.path(OUT_CACHE, "B4_cer_tail_bootstrap.rds"))$boot
fam <- data.table(
  test = c("T1 POC -> CCEI", "T2 POC -> joint hotspot (OR)", "T3 HOLC D vs A (M4 OR)",
           "T4 CER > 1, White", "T5 CER > 1, Black", "T6 CER > 1, Hispanic",
           "T7 CER White - Black", "T8 CER White - Hispanic"),
  p = c(t3$p, t4$p, h5b$p,
        pb(b4[, "White.cer_strat"], 1, "greater"), pb(b4[, "Black.cer_strat"], 1, "greater"),
        pb(b4[, "Hispanic.cer_strat"], 1, "greater"),
        pb(b4[, "WminusB.cer_strat"]), pb(b4[, "WminusH.cer_strat"])))
fam[, `:=`(p_bh = p.adjust(p, "BH"), p_bonferroni = p.adjust(p, "bonferroni"))]
write_tab(fam, "tableS_multiple_testing")
num("n_tests", nrow(fam), 0); num("n_sig_bh", sum(fam$p_bh < 0.05), 0); num("n_sig_bonf", sum(fam$p_bonferroni < 0.05), 0)
num("bootstrap_p_resolution", 1 / (nrow(b4) + 1), 5)
save_numbers("B8_evalues_multiplicity")
print(ev); print(fam)
