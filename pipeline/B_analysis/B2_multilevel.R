# Within-metro models of CCEI and joint hotspot status.

source("pipeline/R/00_config.R"); source("pipeline/R/00_functions.R")
suppressPackageStartupMessages(library(lme4))
m <- read_master()
a <- m[(analytic)]; add_exceed(a)
zs <- function(x) as.numeric(scale(x))
a[, `:=`(poc = zs(pct_poc), pov = zs(pct_poverty), rent = zs(pct_renter), pre60 = zs(pct_pre1960))]
for (v in c("poc", "pov", "rent", "pre60")) a[, (paste0(v, "_cm")) := mean(get(v)), by = cbsa_code]
sd_ccei <- sd(a$ccei)
num("ccei_cbsa_mean_maxabs", max(abs(a[, mean(ccei), by = cbsa_code]$V1)), 3)

# ---- Table 3 ------------------------------------------------------------------------
rhs <- list(M1 = "poc", M2 = "poc + pov", M3 = "poc + pov + rent", M4 = "poc + pov + rent + pre60")
t3 <- rbindlist(lapply(names(rhs), function(k) {
  f <- lm(as.formula(paste("ccei ~", rhs[[k]], "+ factor(cbsa_code)")), data = a)
  robust_coefs(f, a$cbsa_code, c("poc", "pov", "rent", "pre60"))[, `:=`(model = k, aic = AIC(f),
    r2_within = 1 - sum(resid(f)^2) / sum((a$ccei - ave(a$ccei, a$cbsa_code))^2))]
}))
# M5: random POC slope, Mundlak form (within effects identical to FE)
m5 <- lmer(ccei ~ poc + pov + rent + pre60 + poc_cm + pov_cm + rent_cm + pre60_cm + (1 + poc | cbsa_code),
           data = a, REML = TRUE, control = lmerControl(optimizer = "bobyqa"))
t3 <- rbind(t3, robust_coefs(m5, a$cbsa_code, c("poc", "pov", "rent", "pre60"))[, `:=`(model = "M5", r2_within = NA_real_, aic = AIC(m5))], fill = TRUE)
vc5 <- as.data.frame(VarCorr(m5)); sd_slope <- vc5$sdcor[vc5$grp == "cbsa_code" & vc5$var1 == "poc" & is.na(vc5$var2)]
t3[, est_per_sd_ccei := est / sd_ccei]
write_tab(t3, "table3_ccei_within_cbsa")
p4 <- t3[model == "M4" & term == "poc"]
num("m4_poc_beta", p4$est, 3); num("m4_poc_se", p4$se, 3); num("m4_poc_lo", p4$lo, 3); num("m4_poc_hi", p4$hi, 3)
num("m4_poc_per_sd_ccei", p4$est_per_sd_ccei, 2); num("m4_vcov_type", p4$vcov)
num("m1_poc_beta", t3[model == "M1" & term == "poc", est], 3)
for (tm in c("pov", "rent", "pre60")) { x <- t3[model == "M4" & term == tm]
  num(paste0("m4_", tm, "_beta"), x$est, 3); num(paste0("m4_", tm, "_lo"), x$lo, 3); num(paste0("m4_", tm, "_hi"), x$hi, 3) }
num("m5_slope_sd", sd_slope, 3)

# Random-intercept versions (random-intercept specification), for the supplement
ri <- rbindlist(lapply(names(rhs), function(k) {
  f <- lmer(as.formula(paste("ccei ~", rhs[[k]], "+ (1 | cbsa_code)")), data = a, REML = TRUE)
  vc <- as.data.frame(VarCorr(f))
  data.table(model = k, poc = fixef(f)["poc"], sd_cbsa = vc$sdcor[vc$grp == "cbsa_code"], singular = isSingular(f))
}))
write_tab(ri, "tableS_random_intercept_original_spec")

# Region-specific within-CBSA POC slopes
reg <- rbindlist(lapply(c("Northeast", "Midwest", "South", "West"), function(rg) {
  s <- a[region == rg]; f <- lm(ccei ~ poc + pov + rent + pre60 + factor(cbsa_code), data = s)
  robust_coefs(f, s$cbsa_code, "poc")[, `:=`(region = rg, n_tracts = nrow(s), n_cbsa = uniqueN(s$cbsa_code))]
}))
write_tab(reg, "tableS_region_poc_slopes")
for (rg in reg$region) num(paste0("poc_beta_", tolower(rg)), reg[region == rg, est], 3)

# Per-CBSA POC slopes (BLUPs, M5) with conditional SEs: Fig. 4B, all CBSAs
re <- ranef(m5, condVar = TRUE)$cbsa_code; pv <- attr(re, "postVar")
blup <- data.table(cbsa_code = rownames(re), slope = fixef(m5)["poc"] + re[, "poc"], slope_se = sqrt(pv[2, 2, ]))
blup <- merge(blup, unique(a[, .(cbsa_code, cbsa_title, region)]), by = "cbsa_code")
# Black-White CCEI gap by CBSA (Fig. 4A) on the same CBSAs
gap <- a[dominant_group %in% c("Black", "White"), .(ccei = wmean(ccei, total_pop), n = .N), by = .(cbsa_code, dominant_group)]
gap <- dcast(gap, cbsa_code ~ dominant_group, value.var = c("ccei", "n"))
blup <- merge(blup, gap, by = "cbsa_code", all.x = TRUE)
blup[, bw_ccei_gap := fifelse(n_Black >= 10, ccei_Black - ccei_White, NA_real_)]
write_tab(blup, "cbsa_slopes_and_gaps")
num("cbsa_gap_r_dissim", cor(blup$bw_ccei_gap, merge(blup, unique(a[, .(cbsa_code, dissim_bw)]), by = "cbsa_code")$dissim_bw, use = "complete.obs"), 2)

# ---- Table 4 ---------------------------------------------------------------------------
terms4 <- c("poc", "pov", "rent", "pre60")
fl <- glm(j ~ poc + pov + rent + pre60 + factor(cbsa_code), data = a, family = binomial)
fp <- glm(j ~ poc + pov + rent + pre60 + factor(cbsa_code), data = a, family = poisson)
t4 <- rbind(robust_coefs(fl, a$cbsa_code, terms4)[, model := "logistic"],
            robust_coefs(fp, a$cbsa_code, terms4)[, model := "poisson"])
t4[, `:=`(ratio = exp(est), ratio_lo = exp(lo), ratio_hi = exp(hi))]
write_tab(t4, "table4_joint_hotspot")
x <- t4[model == "logistic" & term == "poc"]; num("or_poc", x$ratio, 2); num("or_poc_lo", x$ratio_lo, 2); num("or_poc_hi", x$ratio_hi, 2)
x <- t4[model == "poisson" & term == "poc"];  num("rr_poc", x$ratio, 2); num("rr_poc_lo", x$ratio_lo, 2); num("rr_poc_hi", x$ratio_hi, 2)
for (tm in c("pov", "rent", "pre60")) { x <- t4[model == "logistic" & term == tm]
  num(paste0("or_", tm), x$ratio, 2); num(paste0("or_", tm, "_lo"), x$ratio_lo, 2); num(paste0("or_", tm, "_hi"), x$ratio_hi, 2) }

# Cross-level interaction: does the within-CBSA POC gradient steepen with CBSA segregation?
a[, dis_z := zs(dissim_bw)]
fi <- lm(ccei ~ poc * dis_z + pov + rent + pre60 + factor(cbsa_code), data = a)
gx <- robust_coefs(fi, a$cbsa_code, "poc:dis_z")
write_tab(gx, "tableS_segregation_interaction"); num("seg_interaction_beta", gx$est, 3); num("seg_interaction_p", gx$p, 3)

save_numbers("B2_multilevel")
print(t3[term == "poc"]); print(t4); print(ri)
