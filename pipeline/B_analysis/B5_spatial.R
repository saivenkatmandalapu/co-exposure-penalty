# Spatial lag and spatial error models.

source("pipeline/R/00_config.R"); source("pipeline/R/00_functions.R")
suppressPackageStartupMessages({ library(sf); library(spdep); library(spatialreg); library(metafor); library(Matrix) })
m <- read_master()
a <- m[(analytic)]
zs <- function(x) as.numeric(scale(x))
a[, `:=`(poc = zs(pct_poc), pov = zs(pct_poverty), rent = zs(pct_renter), pre60 = zs(pct_pre1960))]
geo <- st_read(Sys.getenv("COEXP_TRACTS", file.path(DATA_REV, "tracts_study.gpkg")), quiet = TRUE)
geo <- st_transform(geo[geo$GEOID %in% a$GEOID, "GEOID"], 5070)

fm <- ccei ~ poc + pov + rent + pre60
one_cbsa <- function(cc) {
  d <- a[cbsa_code == cc]; g <- geo[match(d$GEOID, geo$GEOID), ]
  nb <- poly2nb(g, queen = TRUE)
  iso <- which(card(nb) == 0)
  if (length(iso)) {                                 # connect islands to nearest tract
    kn <- knn2nb(knearneigh(st_coordinates(st_point_on_surface(g)), k = 1))
    for (i in iso) { nb[[i]] <- kn[[i]]; nb[[kn[[i]]]] <- sort(unique(c(nb[[kn[[i]]]], i))) }
  }
  lw <- nb2listw(nb, style = "W", zero.policy = TRUE)
  ols <- lm(fm, data = d)
  mi <- lm.morantest(ols, lw, zero.policy = TRUE)
  sar <- lagsarlm(fm, data = d, listw = lw, method = "Matrix", zero.policy = TRUE)
  sem <- errorsarlm(fm, data = d, listw = lw, method = "Matrix", zero.policy = TRUE)
  W <- as(lw, "CsparseMatrix"); tr <- trW(W, type = "MC")
  set.seed(SEED); im <- impacts(sar, tr = tr, R = 500); imp <- summary(im, zstats = TRUE, short = TRUE)
  ix <- which(sub(" .*$", "", attr(im, "bnames")) == "poc"); stopifnot(length(ix) == 1)
  se <- function(x) sd(as.matrix(x)[, ix])
  data.table(cbsa_code = cc, n = nrow(d), n_islands = length(iso),
             moran_I = unname(mi$estimate[1]), moran_p = mi$p.value,
             ols_b = coef(ols)["poc"], ols_se = sqrt(vcov(ols)["poc", "poc"]),
             sar_rho = sar$rho, sar_b = coef(sar)["poc"],
             sar_direct = imp$res$direct[ix], sar_indirect = imp$res$indirect[ix], sar_total = imp$res$total[ix],
             sar_direct_se = se(imp$sres$direct), sar_total_se = se(imp$sres$total),
             sem_lambda = sem$lambda, sem_b = coef(sem)["poc"], sem_se = { se_r <- if (!is.null(sem$rest.se)) unname(sem$rest.se[match("poc", names(sem$coefficients))]) else NA_real_   # rest.se is ordered like sem$coefficients (its names are mangled)
               if (!is.finite(se_r)) se_r <- tryCatch(sqrt(diag(sem$resvar))["poc"], error = function(e) NA_real_); se_r },
             aic_ols = AIC(ols), aic_sar = AIC(sar), aic_sem = AIC(sem))
}
cbs <- unique(a$cbsa_code)
if (TEST_MODE) cbs <- a[, .N, by = cbsa_code][order(N)][1:3, cbsa_code]   # code testing only
# Sequential on purpose: spatialreg's dense/sparse solvers call LAPACK, which
# can segfault inside forked (mclapply) workers with Apple's Accelerate BLAS.
res <- rbindlist(lapply(seq_along(cbs), function(i) { cc <- cbs[i]
  msg("  spatial", i, "of", length(cbs), ":", cc)
  tryCatch(one_cbsa(cc), error = function(e) { message(cc, ": ", conditionMessage(e)); NULL }) }))
res <- merge(res, unique(a[, .(cbsa_code, cbsa_title)]), by = "cbsa_code")
write_tab(res, "tableS_spatial_models_by_cbsa")

pool <- function(y, se, label) { f <- rma(yi = y, sei = se, method = "REML")
  data.table(estimate = label, pooled = as.numeric(f$b), lo = f$ci.lb, hi = f$ci.ub, tau = sqrt(f$tau2), k = f$k) }
pl <- rbind(pool(res$ols_b, res$ols_se, "OLS beta"),
            pool(res$sar_direct, res$sar_direct_se, "SAR direct impact"),
            pool(res$sar_total, res$sar_total_se, "SAR total impact"),
            pool(res$sem_b, res$sem_se, "SEM beta"))
write_tab(pl, "tableS_spatial_pooled")
num("spatial_n_cbsa", nrow(res), 0)
num("moran_I_median", median(res$moran_I), 2); num("moran_sig_n", sum(res$moran_p < 0.05), 0)
num("sar_rho_median", median(res$sar_rho), 2)
num("sar_beta_mean", mean(res$sar_b), 3)
for (k in seq_len(nrow(pl))) { key <- gsub("[^a-z]+", "_", tolower(pl$estimate[k]))
  num(paste0("pooled_", key), pl$pooled[k], 2); num(paste0("pooled_", key, "_lo"), pl$lo[k], 2); num(paste0("pooled_", key, "_hi"), pl$hi[k], 2) }
save_numbers("B5_spatial")
print(pl)
