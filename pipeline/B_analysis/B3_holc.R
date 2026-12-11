# HOLC analyses.

source("pipeline/R/00_config.R"); source("pipeline/R/00_functions.R")
suppressPackageStartupMessages({ library(lme4); library(brglm2) })
m <- read_master()
a <- m[(analytic)]; add_exceed(a)
zs <- function(x) as.numeric(scale(x))
prep <- function(d, grade_col = "holc_grade") {
  d <- copy(d)[!is.na(get(grade_col))]
  d[, grade := factor(get(grade_col), levels = c("A", "B", "C", "D"))]
  d[, `:=`(poc = zs(pct_poc), pov = zs(pct_poverty), rent = zs(pct_renter), pre60 = zs(pct_pre1960),
           ldist = zs(log1p(dist_cbd_km)))]
  d[, n_cbsa_grades := uniqueN(grade), by = cbsa_code]
  d[n_cbsa_grades > 1]                                   # CBSAs with one grade carry no within information
}
h <- prep(a)
num("holc_n_tracts", nrow(h), 0); num("holc_n_cbsa", uniqueN(h$cbsa_code), 0)
num("holc_pct_of_sample", 100 * nrow(h) / nrow(a), 1)

# ---- 5A ---------------------------------------------------------------------------------
t5a <- h[, .(n_tracts = .N, n_cbsa = uniqueN(cbsa_code), pop = sum(total_pop),
             ccei = wmean(ccei, total_pop), joint_pct = 100 * wmean(j, total_pop),
             heat_pct = 100 * wmean(h, total_pop), pm_pct = 100 * wmean(p, total_pop),
             pct_black = wmean(pct_nhblack, total_pop), pct_poverty = wmean(pct_poverty, total_pop),
             cer_pooled = wmean(j, total_pop) / (wmean(h, total_pop) * wmean(p, total_pop)),
             dist_cbd_km = wmean(dist_cbd_km, total_pop)), by = grade][order(grade)]
t5a[, cer_strat := sapply(as.character(grade), function(g) cer_strat(h[grade == g]))]
t5a[, joint_ratio_vs_A := joint_pct / joint_pct[1]]
write_tab(t5a, "table5A_holc_descriptives")
for (g in c("A", "B", "C", "D")) { x <- t5a[grade == g]
  num(paste0("holc_n_", g), x$n_tracts, 0); num(paste0("holc_joint_", g), x$joint_pct, 1)
  num(paste0("holc_ccei_", g), x$ccei, 2); num(paste0("holc_cer_", g), x$cer_strat, 2)
  num(paste0("holc_black_", g), x$pct_black, 1); num(paste0("holc_pov_", g), x$pct_poverty, 1) }
num("holc_DA_unadj_ratio", t5a[grade == "D", joint_ratio_vs_A], 2)
dA <- t5a[grade == "A"]; dD <- t5a[grade == "D"]
decH <- data.table(heat_ratio = dD$heat_pct / dA$heat_pct, pm_ratio = dD$pm_pct / dA$pm_pct,
                   dependence_ratio = dD$cer_pooled / dA$cer_pooled, joint_ratio = dD$joint_pct / dA$joint_pct)
write_tab(decH, "decomposition_holc_D_vs_A")
num("holc_DA_heat_ratio", decH$heat_ratio, 2); num("holc_DA_pm_ratio", decH$pm_ratio, 2); num("holc_DA_dep_ratio", decH$dependence_ratio, 2)

# ---- 5B / 5C --------------------------------------------------------------------------------
rhs <- list(M0 = "grade", M1 = "grade + poc", M2 = "grade + poc + pov", M3 = "grade + poc + pov + rent",
            M4 = "grade + poc + pov + rent + pre60", M4_dist = "grade + poc + pov + rent + pre60 + ldist")
fe <- function(d, r, fam = binomial) glm(as.formula(paste("j ~", r, "+ factor(cbsa_code)")), data = d, family = fam)
t5b <- rbindlist(lapply(names(rhs), function(k) {
  rc <- robust_coefs(fe(h, rhs[[k]]), h$cbsa_code, "gradeD"); rc[, model := k] }))
t5b[, `:=`(OR = exp(est), OR_lo = exp(lo), OR_hi = exp(hi), pct_attenuated = 100 * (est[1] - est) / est[1])]
write_tab(t5b, "table5B_holc_sequential")
for (k in names(rhs)) { x <- t5b[model == k]; kk <- tolower(k)
  num(paste0("holc_or_", kk), x$OR, 2); num(paste0("holc_or_", kk, "_lo"), x$OR_lo, 2); num(paste0("holc_or_", kk, "_hi"), x$OR_hi, 2) }
num("holc_pct_attenuated_m4", t5b[model == "M4", pct_attenuated], 1)
t5c <- rbindlist(lapply(c("M0", "M4", "M4_dist"), function(k) {
  rc <- robust_coefs(fe(h, rhs[[k]], poisson), h$cbsa_code, "gradeD"); rc[, model := k] }))
t5c[, `:=`(RR = exp(est), RR_lo = exp(lo), RR_hi = exp(hi))]
write_tab(t5c, "table5C_holc_risk_ratio")
x <- t5c[model == "M4"]; num("holc_rr_m4", x$RR, 2); num("holc_rr_m4_lo", x$RR_lo, 2); num("holc_rr_m4_hi", x$RR_hi, 2)

# Block bootstrap check of the M4 OR
bt <- block_boot(a[!is.na(holc_grade)], function(d) { d <- prep(d)
  x <- try(coef(fe(d, rhs$M4))["gradeD"], silent = TRUE); if (inherits(x, "try-error")) NA_real_ else unname(x) }, B = B_BOOT_GLMM)
saveRDS(bt, file.path(OUT_CACHE, "B3_holc_bootstrap.rds"))
num("holc_or_m4_boot_lo", exp(pct_ci(bt)[1]), 2); num("holc_or_m4_boot_hi", exp(pct_ci(bt)[2]), 2)

# Random-intercept GLMM (random-intercept specification), supplement
gl <- glmer(j ~ grade + poc + pov + rent + pre60 + (1 | cbsa_code), data = h, family = binomial,
            control = glmerControl(optimizer = "bobyqa"))
num("holc_or_m4_glmm", exp(fixef(gl)["gradeD"]), 2)

# ---- Crosswalk rules ------------------------------------------------------------------
rule_fit <- function(label, d) { f <- fe(d, rhs$M4); rc <- robust_coefs(f, d$cbsa_code, "gradeD")
  data.table(rule = label, n = nrow(d), OR = exp(rc$est), lo = exp(rc$lo), hi = exp(rc$hi)) }
alt <- rbind(
  rule_fit("Primary: plurality grade, coverage >= 50%", h),
  rule_fit("Legacy: largest single polygon, any coverage", prep(a, "holc_grade_legacy")),
  rule_fit("Plurality grade, coverage >= 25%", prep(copy(a)[holc_cover >= 0.25][, g2 := holc_plurality], "g2")),
  rule_fit("Plurality grade, coverage >= 75%", prep(copy(a)[holc_cover >= 0.75][, g2 := holc_plurality], "g2")))
d <- copy(a)[holc_cover >= HOLC_MIN_COVER][, `:=`(poc = zs(pct_poc), pov = zs(pct_poverty), rent = zs(pct_renter), pre60 = zs(pct_pre1960))]
fs <- glm(j ~ holc_score + poc + pov + rent + pre60 + factor(cbsa_code), data = d, family = binomial)
rs <- robust_coefs(fs, d$cbsa_code, "holc_score")
alt <- rbind(alt, data.table(rule = "Continuous area-weighted score (per grade step)", n = nrow(d), OR = exp(rs$est), lo = exp(rs$lo), hi = exp(rs$hi)))
write_tab(alt, "tableS_holc_crosswalk_rules")
x <- alt[grepl("^Legacy", rule)]; num("holc_or_legacy", x$OR, 2); num("holc_or_legacy_lo", x$lo, 2); num("holc_or_legacy_hi", x$hi, 2)
x <- alt[grepl("^Continuous", rule)]; num("holc_or_score", x$OR, 2); num("holc_or_score_lo", x$lo, 2); num("holc_or_score_hi", x$hi, 2)

# ---- Regions (Firth, CBSA fixed effects) ------------------------------------------------
regf <- rbindlist(lapply(c("Northeast", "Midwest", "South", "West"), function(rg) {
  d <- prep(a[region == rg])
  f <- glm(j ~ grade + poc + pov + rent + pre60 + factor(cbsa_code), data = d, family = binomial,
           method = "brglmFit", type = "AS_mean")
  co <- summary(f)$coefficients["gradeD", ]
  data.table(region = rg, n = nrow(d), n_cbsa = uniqueN(d$cbsa_code), n_A = sum(d$grade == "A"),
             n_D = sum(d$grade == "D"), hotspots_A = sum(d$j[d$grade == "A"]), hotspots_D = sum(d$j[d$grade == "D"]),
             OR = exp(co[1]), lo = exp(co[1] - 1.96 * co[2]), hi = exp(co[1] + 1.96 * co[2]))
}))
write_tab(regf, "tableS6_holc_region_firth")
for (rg in regf$region) { x <- regf[region == rg]; k2 <- tolower(rg)
  num(paste0("holc_or_", k2), x$OR, 2); num(paste0("holc_or_", k2, "_lo"), x$lo, 2); num(paste0("holc_or_", k2, "_hi"), x$hi, 2)
  num(paste0("holc_nA_", k2), x$n_A, 0); num(paste0("holc_hotspotsA_", k2), x$hotspots_A, 0) }

# ---- Per-CBSA (S7): sample sizes and shrinkage estimates ------------------------------------
ad <- h[grade %in% c("A", "D")][, D := as.integer(grade == "D")]
gs <- glmer(j ~ D + (1 + D | cbsa_code), data = ad, family = binomial, control = glmerControl(optimizer = "bobyqa"))
cf <- coef(gs)$cbsa_code
pc <- ad[, .(n_A = sum(D == 0), n_D = sum(D == 1),
             rate_A = 100 * wmean(j[D == 0], total_pop[D == 0]), rate_D = 100 * wmean(j[D == 1], total_pop[D == 1])),
         by = .(cbsa_code, cbsa_title)]
pc[, gap_pp := rate_D - rate_A][, shrunk_OR := exp(cf[cbsa_code, "D"])]
setorder(pc, -shrunk_OR)
write_tab(pc, "tableS7_holc_per_cbsa")
num("holc_cbsa_with_AD", nrow(pc), 0); num("holc_cbsa_DgtA", sum(pc$gap_pp > 0, na.rm = TRUE), 0)
num("holc_cbsa_shrunkOR_gt1", sum(pc$shrunk_OR > 1), 0)

save_numbers("B3_holc")
print(t5a); print(t5b[, .(model, OR, OR_lo, OR_hi, pct_attenuated, vcov)]); print(t5c); print(alt); print(regf)
