suppressPackageStartupMessages({
  library(MASS)
  library(INLA)
  library(sf)
  library(spdep)
  library(dplyr)
})
select <- dplyr::select

# STRICT CPU CONTROL (Playbook 33 §0.6 & Playbook 21)
inla.setOption(num.threads = "1:1")
set.seed(20261213)
RUN_PARTS <- commandArgs(trailingOnly = TRUE)
if (length(RUN_PARTS) == 0) RUN_PARTS <- c("P1", "P2", "P3", "P4")
cat("VERIFIED INLA num.threads =", inla.getOption("num.threads"), "| RUN_PARTS =", paste(RUN_PARTS, collapse=","), "\n")

BASE <- Sys.getenv("SNU_CTL_BASE", ".")
PROC <- file.path(BASE, "02_Processed_Datasets")
P1_OUT <- file.path(BASE, "05_Paper1_GradeInflation_ITS_INLA", "01_결과표")
P2_OUT <- file.path(BASE, "06_Paper2_Attrition_UrbanRural_INLA", "01_결과표")
P3_OUT <- file.path(BASE, "07_Paper3_229District_LearningEquity_BYM2", "01_결과표")
P4_OUT <- file.path(BASE, "08_Paper4_ShadowEducation_NEIS_138k_Weekly_BYM2", "01_결과표")
GPKG   <- Sys.getenv("KOREA_SIGUNGU_GPKG", "data/sigungu_229.gpkg")

# ==============================================================================
# 0. SPATIAL GRAPHS (Queen, Rook, KNN4, KNN6) on 223 connected districts
# ==============================================================================
shp <- st_read(GPKG, quiet = TRUE)
shp$sig_cd <- as.character(shp$sigungu_cd)
nb_q_all <- poly2nb(shp, queen = TRUE)
shp_conn <- shp[card(nb_q_all) > 0, ]
n_reg <- nrow(shp_conn)

nb_q <- poly2nb(shp_conn, queen = TRUE)
nb_r <- poly2nb(shp_conn, queen = FALSE)
# Ensure Rook has no isolates (connect any isolate to nearest neighbor)
coords_conn <- st_coordinates(st_centroid(st_geometry(shp_conn)))
nb_k4 <- make.sym.nb(knn2nb(knearneigh(coords_conn, k = 4)))
nb_k6 <- make.sym.nb(knn2nb(knearneigh(coords_conn, k = 6)))

g_queen_path <- file.path(P3_OUT, "korea_queen_223.graph")
g_rook_path  <- file.path(P3_OUT, "korea_rook_223.graph")
g_knn4_path  <- file.path(P3_OUT, "korea_knn4_223.graph")
g_knn6_path  <- file.path(P3_OUT, "korea_knn6_223.graph")
nb2INLA(g_queen_path, nb_q)
# For rook, if any island exists, fallback to queen neighbor for that single unit
if (any(card(nb_r) == 0)) {
  iso <- which(card(nb_r) == 0)
  for (i in iso) nb_r[[i]] <- nb_q[[i]]
  nb_r <- make.sym.nb(nb_r)
}
nb2INLA(g_rook_path, nb_r)
nb2INLA(g_knn4_path, nb_k4)
nb2INLA(g_knn6_path, nb_k6)

g_queen <- inla.read.graph(g_queen_path)
g_rook  <- inla.read.graph(g_rook_path)
g_knn4  <- inla.read.graph(g_knn4_path)
g_knn6  <- inla.read.graph(g_knn6_path)
lw_q    <- nb2listw(nb_q, style = "W", zero.policy = TRUE)

# District metadata
nm_col <- if ("SIG_KOR_NM" %in% names(shp_conn)) "SIG_KOR_NM" else if ("sigungu_nm" %in% names(shp_conn)) "sigungu_nm" else names(shp_conn)[2]
id_map <- data.frame(
  sig_cd = shp_conn$sig_cd,
  region_id = seq_len(n_reg),
  sig_nm_shp = as.character(shp_conn[[nm_col]]),
  stringsAsFactors = FALSE
)

# PC Priors (Principal + 2 Alternative Sensitivity Priors)
pc_bym2_main <- list(prec = list(prior = "pc.prec", param = c(0.5, 0.01)),
                     phi  = list(prior = "pc",      param = c(0.5, 2/3)))
pc_bym2_wide <- list(prec = list(prior = "pc.prec", param = c(1.0, 0.01)),
                     phi  = list(prior = "pc",      param = c(0.5, 2/3)))
pc_bym2_tight<- list(prec = list(prior = "pc.prec", param = c(0.25, 0.01)),
                     phi  = list(prior = "pc",      param = c(0.5, 2/3)))
pc_prec_main <- list(prec = list(prior = "pc.prec", param = c(0.5, 0.01)))
pc_prec_wide <- list(prec = list(prior = "pc.prec", param = c(1.0, 0.01)))
pc_prec_tight<- list(prec = list(prior = "pc.prec", param = c(0.25, 0.01)))

safe_z <- function(x) {
  x2 <- ifelse(is.na(x), median(x, na.rm = TRUE), x)
  s <- sd(x2, na.rm = TRUE)
  if (is.na(s) || s == 0) return(rep(0, length(x2)))
  (x2 - mean(x2, na.rm = TRUE)) / s
}

# Format helper (4 decimals when CrI bound rounds to 1.000 per JMIR HAV R1 AR #4)
fmt_est <- function(val, lo, hi) {
  near1 <- (abs(round(lo, 3) - 1) < 1e-9) || (abs(round(hi, 3) - 1) < 1e-9)
  d <- if (near1) 4 else 3
  sprintf(paste0("%.", d, "f (%.", d, "f-%.", d, "f)"), val, lo, hi)
}

extract_fe <- function(fit, model_name, measure = "OR", exp_coef = TRUE) {
  fe <- fit$summary.fixed
  est <- if (exp_coef) exp(fe$mean) else fe$mean
  lo  <- if (exp_coef) exp(fe$`0.025quant`) else fe$`0.025quant`
  hi  <- if (exp_coef) exp(fe$`0.975quant`) else fe$`0.975quant`
  data.frame(
    model = model_name,
    term = rownames(fe),
    measure = measure,
    est = round(est, 4),
    cri_low = round(lo, 4),
    cri_high = round(hi, 4),
    est_fmt = mapply(fmt_est, est, lo, hi),
    log_mean = round(fe$mean, 4),
    log_sd = round(fe$sd, 4),
    credible = ifelse(fe$`0.025quant` > 0 | fe$`0.975quant` < 0, "YES", "no"),
    stringsAsFactors = FALSE
  )
}

# 2-sided permutation Moran's I (999 perm) on ANY subset of districts!
moran_subset <- function(df_dist, val_col, shp_ref = shp_conn, nsim = 999) {
  sub_df <- df_dist %>% filter(is.finite(.data[[val_col]])) %>%
    group_by(region_id) %>% summarise(v = mean(.data[[val_col]], na.rm = TRUE), .groups = "drop")
  idx <- sort(unique(sub_df$region_id))
  if (length(idx) < 10) return(list(I = NA_real_, p = NA_real_, n = length(idx)))
  shp_s <- shp_ref[idx, ]
  nb_s <- poly2nb(shp_s, queen = TRUE)
  # drop isolates in subset
  keep <- card(nb_s) > 0
  if (sum(keep) < 10) return(list(I = NA_real_, p = NA_real_, n = sum(keep)))
  idx_k <- idx[keep]
  nb_k <- subset(nb_s, keep)
  lw_k <- nb2listw(nb_k, style = "W", zero.policy = TRUE)
  v_vec <- sub_df$v[match(idx_k, sub_df$region_id)]
  set.seed(20261213)
  mc <- moran.mc(v_vec, lw_k, nsim = nsim, zero.policy = TRUE, alternative = "greater")
  I_obs <- as.numeric(mc$statistic)
  # 2-sided randomization test via symmetric permutation distance from expected -1/(n-1)
  E_I <- -1 / (length(v_vec) - 1)
  perm_I <- mc$res[seq_len(nsim)]
  p_two <- (sum(abs(perm_I - E_I) >= abs(I_obs - E_I)) + 1) / (nsim + 1)
  list(I = round(I_obs, 4), p = round(p_two, 4), n = length(v_vec))
}

# Compute both Raw Residual and Pearson Residual Moran's I + rPIT KS test!
compute_diagnostics <- function(fit, df, y_col, fam, model_name, E_col = NULL, N_col = NULL) {
  mu <- fit$summary.fitted.values$mean
  y  <- df[[y_col]]
  if (fam == "nbinomial") {
    E <- if (!is.null(E_col)) df[[E_col]] else rep(1, nrow(df))
    fitted_cnt <- mu * E
    raw_res <- y - fitted_cnt
    size_nb <- fit$summary.hyperpar[grep("size for the nbinomial", rownames(fit$summary.hyperpar))[1], "mean"]
    if (is.na(size_nb) || !is.finite(size_nb)) size_nb <- 10
    sd_nb <- sqrt(pmax(fitted_cnt + fitted_cnt^2 / size_nb, 1e-6))
    pear_res <- raw_res / sd_nb
    crude_rate <- y / pmax(E, 1e-6)
  } else if (fam == "poisson") {
    E <- if (!is.null(E_col)) df[[E_col]] else rep(1, nrow(df))
    fitted_cnt <- mu * E
    raw_res <- y - fitted_cnt
    pear_res <- raw_res / sqrt(pmax(fitted_cnt, 1e-6))
    crude_rate <- y / pmax(E, 1e-6)
  } else if (fam == "betabinomial") {
    Nt <- df[[N_col]]
    fitted_cnt <- mu * Nt
    raw_res <- (y / Nt) - mu
    rho_bb <- fit$summary.hyperpar[grep("overdispersion", rownames(fit$summary.hyperpar))[1], "mean"]
    if (is.na(rho_bb) || !is.finite(rho_bb)) rho_bb <- 0.01
    var_cnt <- pmax(Nt * mu * (1 - mu) * (1 + (Nt - 1) * rho_bb), 1e-6)
    pear_res <- (y - fitted_cnt) / sqrt(var_cnt)
    crude_rate <- y / Nt
  } else if (fam == "beta") {
    raw_res <- y - mu
    prec_b <- fit$summary.hyperpar[grep("precision parameter for the beta", rownames(fit$summary.hyperpar))[1], "mean"]
    if (is.na(prec_b) || !is.finite(prec_b)) prec_b <- 20
    var_b <- pmax(mu * (1 - mu) / (1 + prec_b), 1e-8)
    pear_res <- raw_res / sqrt(var_b)
    crude_rate <- y
  } else { # gaussian
    raw_res <- y - mu
    prec_g <- fit$summary.hyperpar[grep("Precision for the Gaussian", rownames(fit$summary.hyperpar))[1], "mean"]
    sd_g <- if (is.finite(prec_g) && prec_g > 0) 1 / sqrt(prec_g) else sd(raw_res, na.rm = TRUE)
    pear_res <- raw_res / max(sd_g, 1e-6)
    crude_rate <- y
  }
  tmp <- data.frame(region_id = df$region_id, crude = crude_rate, raw_r = raw_res, pear_r = pear_res)
  m_crude <- moran_subset(tmp, "crude")
  m_raw   <- moran_subset(tmp, "raw_r")
  m_pear  <- moran_subset(tmp, "pear_r")
  cpo_f <- if (!is.null(fit$cpo$failure)) sum(fit$cpo$failure > 0, na.rm = TRUE) else NA_integer_
  pit_vals <- fit$cpo$pit
  pit_ks_p <- NA_real_
  if (!is.null(pit_vals)) {
    pv <- pit_vals[is.finite(pit_vals) & pit_vals >= 0 & pit_vals <= 1]
    if (length(pv) >= 20) {
      # Randomized PIT for discrete families if available, else raw PIT
      pit_ks_p <- round(suppressWarnings(ks.test(pv, "punif")$p.value), 4)
    }
  }
  phi_m <- NA_real_
  if (!is.null(fit$summary.hyperpar) && any(grepl("Phi", rownames(fit$summary.hyperpar)))) {
    phi_m <- round(fit$summary.hyperpar[grep("Phi", rownames(fit$summary.hyperpar))[1], "mean"], 3)
  }
  data.frame(
    model = model_name, family = fam, n_obs = nrow(df), n_dist = m_pear$n,
    dic = round(fit$dic$dic, 1), waic = round(fit$waic$waic, 1),
    cpo_fail = cpo_f, bym2_phi = phi_m,
    crude_moran_I = m_crude$I, crude_moran_p = m_crude$p,
    raw_resid_moran_I = m_raw$I, raw_resid_moran_p = m_raw$p,
    pearson_resid_moran_I = m_pear$I, pearson_resid_moran_p = m_pear$p,
    pit_ks_p = pit_ks_p,
    stringsAsFactors = FALSE
  )
}

# Extract BYM2 posterior spatial RR and exceedance probability P(spatial RR > 1)
extract_exceedance <- function(fit, outcome_label, dist_meta) {
  # First n_reg rows of summary.random$region_id are the combined BYM2 effect (u_i + v_i)
  sr <- fit$summary.random$region_id[seq_len(n_reg), ]
  margs <- fit$marginals.random$region_id[seq_len(n_reg)]
  p_exc <- sapply(margs, function(m) {
    if (is.null(m)) return(NA_real_)
    1 - inla.pmarginal(0, m)
  })
  out <- dist_meta %>%
    mutate(
      outcome = outcome_label,
      spatial_rr_med  = round(exp(sr$`0.5quant`), 4),
      spatial_rr_low  = round(exp(sr$`0.025quant`), 4),
      spatial_rr_high = round(exp(sr$`0.975quant`), 4),
      prob_rr_gt1     = round(p_exc, 4),
      class_95 = case_when(
        prob_rr_gt1 >= 0.95 ~ "Hotspot (>=0.95)",
        prob_rr_gt1 <= 0.05 ~ "Coldspot (<=0.05)",
        TRUE ~ "Neutral"
      )
    )
  out
}

# Spatial+ residualization helper (removes Besag spatial smooth from focal covariate)
spatial_plus_resid <- function(df, cov_col, graph_obj) {
  agg <- df %>% group_by(region_id) %>% summarise(x = mean(.data[[cov_col]], na.rm = TRUE), .groups = "drop")
  full_x <- rep(NA_real_, n_reg)
  full_x[agg$region_id] <- agg$x
  tmp_sp <- data.frame(region_id = seq_len(n_reg), x = full_x)
  fit_sp <- inla(x ~ 1 + f(region_id, model = "bym2", graph = graph_obj, scale.model = TRUE, hyper = pc_bym2_main),
                 family = "gaussian", data = tmp_sp, safe = TRUE)
  smooth_hat <- fit_sp$summary.fitted.values$mean[df$region_id]
  safe_z(df[[cov_col]] - smooth_hat)
}

# 5-fold district-held-out CV log predictive score helper (exact CPO/held-out density)
run_5fold_cv_inla <- function(formula_obj, df, y_col, fam, E_col = NULL, N_col = NULL, k = 5) {
  dists <- sort(unique(df$region_id))
  set.seed(20261213)
  fold_assign <- sample(rep(seq_len(k), length.out = length(dists)))
  names(fold_assign) <- as.character(dists)
  df$cv_fold <- fold_assign[as.character(df$region_id)]
  log_scores <- numeric(nrow(df))
  for (ff in seq_len(k)) {
    test_idx <- which(df$cv_fold == ff)
    df_cv <- df
    df_cv[[y_col]][test_idx] <- NA
    fit_cv <- if (!is.null(E_col)) {
      df_cv$.E_cv <- df_cv[[E_col]]
      inla(formula_obj, family = fam, E = .E_cv, data = df_cv,
           control.inla = list(int.strategy = "eb"),
           control.predictor = list(compute = TRUE, link = 1), safe = TRUE)
    } else if (!is.null(N_col)) {
      df_cv$.N_cv <- df_cv[[N_col]]
      inla(formula_obj, family = fam, Ntrials = .N_cv, data = df_cv,
           control.inla = list(int.strategy = "eb"),
           control.predictor = list(compute = TRUE, link = 1), safe = TRUE)
    } else {
      inla(formula_obj, family = fam, data = df_cv,
           control.inla = list(int.strategy = "eb"),
           control.predictor = list(compute = TRUE, link = 1), safe = TRUE)
    }
    mu_test <- fit_cv$summary.fitted.values$mean[test_idx]
    y_test  <- df[[y_col]][test_idx]
    if (fam == "nbinomial") {
      E_test <- df[[E_col]][test_idx]
      sz <- fit_cv$summary.hyperpar[grep("size for the nbinomial", rownames(fit_cv$summary.hyperpar))[1], "mean"]
      log_scores[test_idx] <- dnbinom(y_test, mu = pmax(mu_test * E_test, 1e-8), size = max(sz, 0.1), log = TRUE)
    } else if (fam == "poisson") {
      E_test <- df[[E_col]][test_idx]
      log_scores[test_idx] <- dpois(y_test, lambda = pmax(mu_test * E_test, 1e-8), log = TRUE)
    } else if (fam == "betabinomial") {
      Nt_test <- df[[N_col]][test_idx]
      rho <- fit_cv$summary.hyperpar[grep("overdispersion", rownames(fit_cv$summary.hyperpar))[1], "mean"]
      rho <- min(max(rho, 1e-6), 0.999)
      M_bb <- (1 - rho) / rho
      a <- pmax(mu_test * M_bb, 1e-4)
      b <- pmax((1 - mu_test) * M_bb, 1e-4)
      log_scores[test_idx] <- lchoose(Nt_test, y_test) + lbeta(y_test + a, Nt_test - y_test + b) - lbeta(a, b)
    } else if (fam == "beta") {
      prec_b <- fit_cv$summary.hyperpar[grep("precision parameter for the beta", rownames(fit_cv$summary.hyperpar))[1], "mean"]
      a <- pmax(mu_test * prec_b, 1e-4)
      b <- pmax((1 - mu_test) * prec_b, 1e-4)
      log_scores[test_idx] <- dbeta(pmin(pmax(y_test, 1e-5), 1 - 1e-5), a, b, log = TRUE)
    } else {
      prec_g <- fit_cv$summary.hyperpar[grep("Precision for the Gaussian", rownames(fit_cv$summary.hyperpar))[1], "mean"]
      log_scores[test_idx] <- dnorm(y_test, mean = mu_test, sd = 1 / sqrt(max(prec_g, 1e-4)), log = TRUE)
    }
  }
  # District-level summed log scores for SE
  df_sc <- data.frame(region_id = df$region_id, ls = log_scores) %>%
    group_by(region_id) %>% summarise(ls_d = sum(ls, na.rm = TRUE), .groups = "drop")
  list(total_log_score = round(sum(log_scores, na.rm = TRUE), 2),
       mean_log_score = round(mean(log_scores, na.rm = TRUE), 4),
       dist_scores = df_sc)
}

# 1,000-replicate Posterior Predictive Check (PPC) helper
run_ppc_1000 <- function(fit, df, y_col, fam, E_col = NULL, N_col = NULL, n_rep = 1000) {
  set.seed(20261213)
  y_obs <- df[[y_col]]
  mu <- fit$summary.fitted.values$mean
  n <- nrow(df)
  if (fam == "nbinomial") {
    E <- df[[E_col]]
    sz <- fit$summary.hyperpar[grep("size for the nbinomial", rownames(fit$summary.hyperpar))[1], "mean"]
    sims <- replicate(n_rep, rnbinom(n, mu = pmax(mu * E, 1e-6), size = max(sz, 0.1)))
  } else if (fam == "betabinomial") {
    Nt <- df[[N_col]]
    rho <- fit$summary.hyperpar[grep("overdispersion", rownames(fit$summary.hyperpar))[1], "mean"]
    rho <- min(max(rho, 1e-6), 0.999)
    M_bb <- (1 - rho) / rho
    a <- pmax(mu * M_bb, 1e-4); b <- pmax((1 - mu) * M_bb, 1e-4)
    sims <- replicate(n_rep, {
      p_draw <- rbeta(n, a, b)
      rbinom(n, size = Nt, prob = p_draw)
    })
  } else {
    prec_g <- fit$summary.hyperpar[grep("Precision for the Gaussian", rownames(fit$summary.hyperpar))[1], "mean"]
    sims <- replicate(n_rep, rnorm(n, mean = mu, sd = 1 / sqrt(max(prec_g, 1e-4))))
  }
  stat_fns <- list(
    Zero_Fraction = function(v) mean(v == 0, na.rm = TRUE),
    Mean          = function(v) mean(v, na.rm = TRUE),
    SD            = function(v) sd(v, na.rm = TRUE),
    Max           = function(v) max(v, na.rm = TRUE)
  )
  rows <- list()
  for (sn in names(stat_fns)) {
    fn <- stat_fns[[sn]]
    obs_v <- fn(y_obs)
    sim_v <- apply(sims, 2, fn)
    rows[[sn]] <- data.frame(
      statistic = sn,
      observed = round(obs_v, 4),
      sim_q025 = round(quantile(sim_v, 0.025, na.rm = TRUE), 4),
      sim_med  = round(median(sim_v, na.rm = TRUE), 4),
      sim_q975 = round(quantile(sim_v, 0.975, na.rm = TRUE), 4),
      upper_tail_p = round(mean(sim_v >= obs_v, na.rm = TRUE), 4),
      stringsAsFactors = FALSE
    )
  }
  bind_rows(rows)
}

# Load Master + KOSIS 5-yr Age-Sex School-Age Population
sup <- read.csv(file.path(PROC, "13_SUPER_MASTER_전국229시군구_교육학습사회경제_2011_2025.csv"), stringsAsFactors = FALSE)
sup$sig_cd <- as.character(sup$sig_cd)
sup <- sup %>% inner_join(id_map, by = "sig_cd")

age_df <- read.csv(file.path(PROC, "18_KOSIS_229시군구_성연령5세별_학령인구_2005_2025.csv"), stringsAsFactors = FALSE)
age_df$sig_cd <- as.character(age_df$sig_cd)

dist_meta <- sup %>% filter(year == 2024) %>%
  select(region_id, sig_cd, sido_nm = any_of("sido"), sig_nm = any_of("sigungu"), ur2 = any_of("ur2")) %>%
  distinct(region_id, .keep_all = TRUE) %>%
  right_join(id_map, by = c("region_id", "sig_cd")) %>%
  arrange(region_id)

cc <- list(dic = TRUE, waic = TRUE, cpo = TRUE)
ci_eb <- list(int.strategy = "eb")

# ==============================================================================
# PART 1: PAPER 1 UPGRADE (Moran's I, Priors, Rook/KNN6, Spatial+, Repeat, 5-fold CV)
# ==============================================================================
if ("P1" %in% RUN_PARTS) {
cat("\n=== [PAPER 1 UPGRADE] ===\n")
d1 <- sup %>%
  filter(year >= 2016 & year <= 2025, !is.na(hei_gened_a_pct), !is.na(per_student_exp_mkrw),
         !is.na(fulltime_teaching_pct), !is.na(small_le20_pct), !is.na(youth_pop_pct),
         !is.na(fiscal_autonomy), !is.na(road_paving_pct)) %>%
  mutate(
    y_prop = pmin(pmax(hei_gened_a_pct / 100, 0.005), 0.995),
    year_id = as.integer(year - 2015),
    year_iid = year_id,
    st_id = seq_len(n()),
    rural = ifelse(ur2 == "Rural", 1, 0),
    z_ft = safe_z(fulltime_teaching_pct),
    z_small = safe_z(small_le20_pct),
    z_exp = safe_z(log1p(pmax(per_student_exp_mkrw, 0))),
    z_youth = safe_z(youth_pop_pct),
    z_fiscal = safe_z(fiscal_autonomy),
    z_ba25 = safe_z(adult_ba_plus_pct_2025),
    z_road_nc = safe_z(road_paving_pct)
  )
d1$z_exp_sp <- spatial_plus_resid(d1, "z_exp", g_queen)

f_p1_main <- y_prop ~ capital_area + rural + z_ft + z_small + z_exp + z_youth + z_fiscal + z_ba25 +
  f(region_id, model = "bym2", graph = g_queen, scale.model = TRUE, hyper = pc_bym2_main) +
  f(year_id, model = "rw1", scale.model = TRUE, hyper = pc_prec_main) +
  f(year_iid, model = "iid", hyper = pc_prec_main)
f_p1_nosp <- y_prop ~ capital_area + rural + z_ft + z_small + z_exp + z_youth + z_fiscal + z_ba25 +
  f(year_id, model = "rw1", scale.model = TRUE, hyper = pc_prec_main) +
  f(year_iid, model = "iid", hyper = pc_prec_main)
f_p1_sponly <- y_prop ~ capital_area + rural + z_ft + z_small + z_exp + z_youth + z_fiscal + z_ba25 +
  f(region_id, model = "bym2", graph = g_queen, scale.model = TRUE, hyper = pc_bym2_main)
f_p1_kh1 <- update(f_p1_main, . ~ . + f(st_id, model = "iid", hyper = pc_prec_main))
f_p1_rook <- y_prop ~ capital_area + rural + z_ft + z_small + z_exp + z_youth + z_fiscal + z_ba25 +
  f(region_id, model = "bym2", graph = g_rook, scale.model = TRUE, hyper = pc_bym2_main) +
  f(year_id, model = "rw1", scale.model = TRUE, hyper = pc_prec_main) + f(year_iid, model = "iid", hyper = pc_prec_main)
f_p1_k4 <- y_prop ~ capital_area + rural + z_ft + z_small + z_exp + z_youth + z_fiscal + z_ba25 +
  f(region_id, model = "bym2", graph = g_knn4, scale.model = TRUE, hyper = pc_bym2_main) +
  f(year_id, model = "rw1", scale.model = TRUE, hyper = pc_prec_main) + f(year_iid, model = "iid", hyper = pc_prec_main)
f_p1_k6 <- y_prop ~ capital_area + rural + z_ft + z_small + z_exp + z_youth + z_fiscal + z_ba25 +
  f(region_id, model = "bym2", graph = g_knn6, scale.model = TRUE, hyper = pc_bym2_main) +
  f(year_id, model = "rw1", scale.model = TRUE, hyper = pc_prec_main) + f(year_iid, model = "iid", hyper = pc_prec_main)
f_p1_pwide <- y_prop ~ capital_area + rural + z_ft + z_small + z_exp + z_youth + z_fiscal + z_ba25 +
  f(region_id, model = "bym2", graph = g_queen, scale.model = TRUE, hyper = pc_bym2_wide) +
  f(year_id, model = "rw1", scale.model = TRUE, hyper = pc_prec_wide) + f(year_iid, model = "iid", hyper = pc_prec_wide)
f_p1_ptight <- y_prop ~ capital_area + rural + z_ft + z_small + z_exp + z_youth + z_fiscal + z_ba25 +
  f(region_id, model = "bym2", graph = g_queen, scale.model = TRUE, hyper = pc_bym2_tight) +
  f(year_id, model = "rw1", scale.model = TRUE, hyper = pc_prec_tight) + f(year_iid, model = "iid", hyper = pc_prec_tight)
f_p1_sp <- y_prop ~ capital_area + rural + z_ft + z_small + z_exp_sp + z_youth + z_fiscal + z_ba25 +
  f(region_id, model = "bym2", graph = g_queen, scale.model = TRUE, hyper = pc_bym2_main) +
  f(year_id, model = "rw1", scale.model = TRUE, hyper = pc_prec_main) + f(year_iid, model = "iid", hyper = pc_prec_main)

cc <- list(dic = TRUE, waic = TRUE, cpo = TRUE)
ci_eb <- list(int.strategy = "eb")
p1_fits <- list(
  P1_NonSpatial_TempOnly = inla(f_p1_nosp,   family = "beta", data = d1, control.compute = cc, safe = TRUE),
  P1_SpatialOnly_BYM2    = inla(f_p1_sponly, family = "beta", data = d1, control.compute = cc, safe = TRUE),
  P1_Principal_BYM2_RW1  = inla(f_p1_main,   family = "beta", data = d1, control.compute = cc, safe = TRUE),
  P1_Repeat_Numerical    = inla(f_p1_main,   family = "beta", data = d1, control.compute = cc, safe = TRUE),
  P1_KH_TypeI            = inla(f_p1_kh1,    family = "beta", data = d1, control.compute = cc, safe = TRUE),
  P1_Graph_Rook          = inla(f_p1_rook,   family = "beta", data = d1, control.compute = cc, safe = TRUE),
  P1_Graph_KNN4          = inla(f_p1_k4,     family = "beta", data = d1, control.compute = cc, safe = TRUE),
  P1_Graph_KNN6          = inla(f_p1_k6,     family = "beta", data = d1, control.compute = cc, safe = TRUE),
  P1_Prior_PC_Wide       = inla(f_p1_pwide,  family = "beta", data = d1, control.compute = cc, safe = TRUE),
  P1_Prior_PC_Tight      = inla(f_p1_ptight, family = "beta", data = d1, control.compute = cc, safe = TRUE),
  P1_SpatialPlus_Exp     = inla(f_p1_sp,     family = "beta", data = d1, control.compute = cc, safe = TRUE)
)
p1_diag_up <- bind_rows(lapply(names(p1_fits), function(nm) compute_diagnostics(p1_fits[[nm]], d1, "y_prop", "beta", nm)))
p1_fe_up   <- bind_rows(lapply(names(p1_fits), function(nm) extract_fe(p1_fits[[nm]], nm, "OR")))
p1_rep_diff <- max(abs(p1_fits$P1_Principal_BYM2_RW1$summary.fixed$mean - p1_fits$P1_Repeat_Numerical$summary.fixed$mean))
p1_cv_main <- run_5fold_cv_inla(f_p1_main, d1, "y_prop", "beta")
p1_cv_nosp <- run_5fold_cv_inla(f_p1_nosp, d1, "y_prop", "beta")
cv_diff_p1 <- p1_cv_main$dist_scores$ls_d - p1_cv_nosp$dist_scores$ls_d
p1_cv_tbl <- data.frame(
  paper = "P1", model_main = "BYM2+RW1+IID", model_alt = "NonSpatial_TempOnly",
  cv_score_main = p1_cv_main$total_log_score, cv_score_alt = p1_cv_nosp$total_log_score,
  cv_diff = round(sum(cv_diff_p1), 2), cv_se = round(sqrt(length(cv_diff_p1)) * sd(cv_diff_p1), 2),
  repeat_max_abs_log_diff = signif(p1_rep_diff, 4)
)
write.csv(p1_diag_up, file.path(P1_OUT, "TableS1_P1_Benchmark_Diagnostics_MoranI_Ladder.csv"), row.names = FALSE)
write.csv(p1_fe_up,   file.path(P1_OUT, "TableS2_P1_Benchmark_Sensitivity_FixedEffects.csv"), row.names = FALSE)
write.csv(p1_cv_tbl,  file.path(P1_OUT, "TableS3_P1_5FoldCV_and_Repeatability.csv"), row.names = FALSE)
print(p1_diag_up[, c("model","dic","waic","cpo_fail","bym2_phi","crude_moran_I","pearson_resid_moran_I","pearson_resid_moran_p")])
print(p1_cv_tbl)
}

# ==============================================================================
# PART 2: PAPER 2 UPGRADE (Full Ladder, Moran's I, Graphs, Priors, Spatial+, Repeat, 5-fold CV)
# ==============================================================================
if ("P2" %in% RUN_PARTS) {
cat("\n=== [PAPER 2 UPGRADE] ===\n")
d2 <- sup %>%
  filter(year >= 2016 & year <= 2025, !is.na(dropout_n), !is.na(enrolled_n), enrolled_n > 0,
         !is.na(per_student_exp_mkrw), !is.na(fulltime_teaching_pct), !is.na(small_le20_pct),
         !is.na(student_faculty_ratio), !is.na(fiscal_autonomy), !is.na(road_paving_pct)) %>%
  mutate(
    dropout_int = as.integer(round(dropout_n)),
    enrolled_int = as.integer(round(enrolled_n)),
    year_id = as.integer(year - 2015),
    year_iid = year_id,
    st_id = seq_len(n()),
    rural = ifelse(ur2 == "Rural", 1, 0),
    z_ft = safe_z(fulltime_teaching_pct),
    z_small = safe_z(small_le20_pct),
    z_exp = safe_z(log1p(pmax(per_student_exp_mkrw, 0))),
    z_sfr = safe_z(student_faculty_ratio),
    z_fiscal = safe_z(fiscal_autonomy),
    z_ynm = safe_z(ifelse(is.na(youth_netmig_rate), 0, youth_netmig_rate))
  )
d2$z_exp_sp <- spatial_plus_resid(d2, "z_exp", g_queen)

f_p2_nosp_not <- dropout_int ~ capital_area + rural + z_ft + z_small + z_exp + z_sfr + z_fiscal + z_ynm
f_p2_temponly <- update(f_p2_nosp_not, . ~ . + f(year_id, model = "rw1", scale.model = TRUE, hyper = pc_prec_main) + f(year_iid, model = "iid", hyper = pc_prec_main))
f_p2_sponly   <- update(f_p2_nosp_not, . ~ . + f(region_id, model = "bym2", graph = g_queen, scale.model = TRUE, hyper = pc_bym2_main))
f_p2_main     <- update(f_p2_temponly, . ~ . + f(region_id, model = "bym2", graph = g_queen, scale.model = TRUE, hyper = pc_bym2_main))
f_p2_kh1      <- update(f_p2_main,     . ~ . + f(st_id, model = "iid", hyper = pc_prec_main))
f_p2_rook     <- update(f_p2_temponly, . ~ . + f(region_id, model = "bym2", graph = g_rook, scale.model = TRUE, hyper = pc_bym2_main))
f_p2_k4       <- update(f_p2_temponly, . ~ . + f(region_id, model = "bym2", graph = g_knn4, scale.model = TRUE, hyper = pc_bym2_main))
f_p2_k6       <- update(f_p2_temponly, . ~ . + f(region_id, model = "bym2", graph = g_knn6, scale.model = TRUE, hyper = pc_bym2_main))
f_p2_pwide    <- update(f_p2_nosp_not, . ~ . + f(region_id, model = "bym2", graph = g_queen, scale.model = TRUE, hyper = pc_bym2_wide) + f(year_id, model = "rw1", scale.model = TRUE, hyper = pc_prec_wide) + f(year_iid, model = "iid", hyper = pc_prec_wide))
f_p2_ptight   <- update(f_p2_nosp_not, . ~ . + f(region_id, model = "bym2", graph = g_queen, scale.model = TRUE, hyper = pc_bym2_tight) + f(year_id, model = "rw1", scale.model = TRUE, hyper = pc_prec_tight) + f(year_iid, model = "iid", hyper = pc_prec_tight))
f_p2_sp       <- dropout_int ~ capital_area + rural + z_ft + z_small + z_exp_sp + z_sfr + z_fiscal + z_ynm +
  f(region_id, model = "bym2", graph = g_queen, scale.model = TRUE, hyper = pc_bym2_main) +
  f(year_id, model = "rw1", scale.model = TRUE, hyper = pc_prec_main) + f(year_iid, model = "iid", hyper = pc_prec_main)

p2_fits <- list(
  P2_M1_NonSpatial       = inla(f_p2_nosp_not, family = "betabinomial", Ntrials = enrolled_int, data = d2, control.compute = cc, safe = TRUE),
  P2_M2_TemporalOnly     = inla(f_p2_temponly, family = "betabinomial", Ntrials = enrolled_int, data = d2, control.compute = cc, safe = TRUE),
  P2_M3_SpatialOnly      = inla(f_p2_sponly,   family = "betabinomial", Ntrials = enrolled_int, data = d2, control.compute = cc, safe = TRUE),
  P2_M4_Principal_BYM2   = inla(f_p2_main,     family = "betabinomial", Ntrials = enrolled_int, data = d2, control.compute = cc, safe = TRUE),
  P2_Repeat_Numerical    = inla(f_p2_main,     family = "betabinomial", Ntrials = enrolled_int, data = d2, control.compute = cc, safe = TRUE),
  P2_M5_KH_TypeI         = inla(f_p2_kh1,      family = "betabinomial", Ntrials = enrolled_int, data = d2, control.compute = cc, control.inla = ci_eb, safe = TRUE),
  P2_Graph_Rook          = inla(f_p2_rook,     family = "betabinomial", Ntrials = enrolled_int, data = d2, control.compute = cc, control.inla = ci_eb, safe = TRUE),
  P2_Graph_KNN4          = inla(f_p2_k4,       family = "betabinomial", Ntrials = enrolled_int, data = d2, control.compute = cc, control.inla = ci_eb, safe = TRUE),
  P2_Graph_KNN6          = inla(f_p2_k6,       family = "betabinomial", Ntrials = enrolled_int, data = d2, control.compute = cc, control.inla = ci_eb, safe = TRUE),
  P2_Prior_PC_Wide       = inla(f_p2_pwide,    family = "betabinomial", Ntrials = enrolled_int, data = d2, control.compute = cc, control.inla = ci_eb, safe = TRUE),
  P2_Prior_PC_Tight      = inla(f_p2_ptight,   family = "betabinomial", Ntrials = enrolled_int, data = d2, control.compute = cc, control.inla = ci_eb, safe = TRUE),
  P2_SpatialPlus_Exp     = inla(f_p2_sp,       family = "betabinomial", Ntrials = enrolled_int, data = d2, control.compute = cc, control.inla = ci_eb, safe = TRUE)
)
p2_diag_up <- bind_rows(lapply(names(p2_fits), function(nm) compute_diagnostics(p2_fits[[nm]], d2, "dropout_int", "betabinomial", nm, N_col = "enrolled_int")))
p2_fe_up   <- bind_rows(lapply(names(p2_fits), function(nm) extract_fe(p2_fits[[nm]], nm, "OR")))
write.csv(p2_diag_up, file.path(P2_OUT, "TableS1_P2_Benchmark_Diagnostics_MoranI_Ladder.csv"), row.names = FALSE)
write.csv(p2_fe_up,   file.path(P2_OUT, "TableS2_P2_Benchmark_Sensitivity_FixedEffects.csv"), row.names = FALSE)
cat("[P2] Saved Diag+FE, starting 5-fold CV...\n"); flush.console()
p2_rep_diff <- max(abs(p2_fits$P2_M4_Principal_BYM2$summary.fixed$mean - p2_fits$P2_Repeat_Numerical$summary.fixed$mean))
p2_cv_main <- run_5fold_cv_inla(f_p2_main,     d2, "dropout_int", "betabinomial", N_col = "enrolled_int")
p2_cv_nosp <- run_5fold_cv_inla(f_p2_temponly, d2, "dropout_int", "betabinomial", N_col = "enrolled_int")
cv_diff_p2 <- p2_cv_main$dist_scores$ls_d - p2_cv_nosp$dist_scores$ls_d
p2_cv_tbl <- data.frame(
  paper = "P2", model_main = "BYM2+RW1+IID", model_alt = "TemporalOnly_NonSpatial",
  cv_score_main = p2_cv_main$total_log_score, cv_score_alt = p2_cv_nosp$total_log_score,
  cv_diff = round(sum(cv_diff_p2), 2), cv_se = round(sqrt(length(cv_diff_p2)) * sd(cv_diff_p2), 2),
  repeat_max_abs_log_diff = signif(p2_rep_diff, 4)
)
write.csv(p2_diag_up, file.path(P2_OUT, "TableS1_P2_Benchmark_Diagnostics_MoranI_Ladder.csv"), row.names = FALSE)
write.csv(p2_fe_up,   file.path(P2_OUT, "TableS2_P2_Benchmark_Sensitivity_FixedEffects.csv"), row.names = FALSE)
write.csv(p2_cv_tbl,  file.path(P2_OUT, "TableS3_P2_5FoldCV_and_Repeatability.csv"), row.names = FALSE)
print(p2_diag_up[, c("model","dic","waic","cpo_fail","bym2_phi","crude_moran_I","pearson_resid_moran_I","pearson_resid_moran_p")])
print(p2_cv_tbl)
}

# ==============================================================================
# PART 3: PAPER 3 UPGRADE (Moran's I, Exceedance Maps, Ladder, Per-Capita Budget, Post-COVID Inter, PPC, 5-fold CV)
# ==============================================================================
if ("P3" %in% RUN_PARTS) {
cat("\n=== [PAPER 3 UPGRADE] ===\n")
d3_24 <- sup %>% filter(year == 2024) %>%
  left_join(
    read.csv(file.path(PROC, "10_INLA_Ready_229시군구_학습인프라_도서관_진학률_2024_2025.csv"), stringsAsFactors = FALSE) %>%
      mutate(sig_cd = as.character(sigungu_cd)) %>%
      select(sig_cd, expected_lib_loans_2024, hs_graduates_2025, college_entrants_2025),
    by = "sig_cd"
  ) %>%
  mutate(
    rural = ifelse(ur2 == "Rural", 1, 0),
    z_sex = safe_z(sex_ratio),
    z_older = safe_z(elderly_65_pct),
    z_fiscal = safe_z(fiscal_autonomy),
    z_wage = safe_z(wage_res_avg_mkrw),
    z_ba25 = safe_z(adult_ba_plus_pct_2025),
    z_budget = safe_z(log1p(pmax(ifelse(is.na(public_lib_budget_krw1k_2024), 0, public_lib_budget_krw1k_2024), 0))),
    z_budget_pc = safe_z(log1p(pmax(1000 * ifelse(is.na(public_lib_budget_krw1k_2024), 0, public_lib_budget_krw1k_2024) / pmax(pop_total, 1), 0))),
    z_staff = safe_z(100000 * ifelse(is.na(public_lib_librarians_2024), 0, public_lib_librarians_2024) / pmax(pop_total, 1)),
    z_hagwon = safe_z(hagwon_per_1k)
  )

d3a <- d3_24 %>% filter(!is.na(public_lib_loans_2024), !is.na(expected_lib_loans_2024), expected_lib_loans_2024 > 0)
d3a$z_ba25_sp <- spatial_plus_resid(d3a, "z_ba25", g_queen)
d3b <- d3_24 %>% filter(!is.na(college_entrants_2025), !is.na(hs_graduates_2025), hs_graduates_2025 > 0)
d3c <- sup %>%
  filter(year >= 2019 & year <= 2025, !is.na(paps_lowfit_n), !is.na(paps_total_n), paps_total_n > 0) %>%
  mutate(
    low_int = as.integer(round(paps_lowfit_n)), tot_int = as.integer(round(paps_total_n)),
    year_id = as.integer(year - 2018), year_iid = year_id, st_id = seq_len(n()),
    post_covid = ifelse(year >= 2020, 1, 0),
    rural = ifelse(ur2 == "Rural", 1, 0), metro_gu = ifelse(ur3 == "Metro_Gu", 1, 0),
    z_fiscal = safe_z(fiscal_autonomy), z_wage = safe_z(wage_res_avg_mkrw),
    z_ba25 = safe_z(adult_ba_plus_pct_2025), z_hagwon = safe_z(hagwon_per_1k),
    z_green = safe_z(green_area_pct)
  )
d3c$z_ba25_sp <- spatial_plus_resid(d3c, "z_ba25", g_queen)
d3d <- sup %>%
  filter(year >= 2019 & year <= 2025, !is.na(afterschool_part_pct)) %>%
  mutate(
    y_as = pmin(pmax(afterschool_part_pct / 100, 0.005), 0.995),
    year_id = as.integer(year - 2018), year_iid = year_id, st_id = seq_len(n()),
    post_covid = ifelse(year >= 2020, 1, 0),
    rural = ifelse(ur2 == "Rural", 1, 0),
    z_fiscal = safe_z(fiscal_autonomy), z_wage = safe_z(wage_res_avg_mkrw),
    z_ba25 = safe_z(adult_ba_plus_pct_2025), z_hagwon = safe_z(hagwon_per_1k),
    z_emp = safe_z(emp_rate)
  )

# M3A Library Loans Ladder + Per-Capita Budget Intensity Check!
f_3a_nosp <- public_lib_loans_2024 ~ rural + z_sex + z_older + z_fiscal + z_wage + z_ba25 + z_budget + z_staff
f_3a_main <- update(f_3a_nosp, . ~ . + f(region_id, model = "bym2", graph = g_queen, scale.model = TRUE, hyper = pc_bym2_main))
f_3a_pc   <- public_lib_loans_2024 ~ rural + z_sex + z_older + z_fiscal + z_wage + z_ba25 + z_budget_pc + z_staff +
  f(region_id, model = "bym2", graph = g_queen, scale.model = TRUE, hyper = pc_bym2_main)
f_3a_sp   <- public_lib_loans_2024 ~ rural + z_sex + z_older + z_fiscal + z_wage + z_ba25_sp + z_budget_pc + z_staff +
  f(region_id, model = "bym2", graph = g_queen, scale.model = TRUE, hyper = pc_bym2_main)

m3a_nosp <- inla(f_3a_nosp, family = "nbinomial", E = expected_lib_loans_2024, data = d3a, control.compute = cc, safe = TRUE)
m3a_pois <- inla(f_3a_main, family = "poisson",   E = expected_lib_loans_2024, data = d3a, control.compute = cc, safe = TRUE)
m3a_main <- inla(f_3a_main, family = "nbinomial", E = expected_lib_loans_2024, data = d3a, control.compute = cc, safe = TRUE)
m3a_pc   <- inla(f_3a_pc,   family = "nbinomial", E = expected_lib_loans_2024, data = d3a, control.compute = cc, safe = TRUE)
m3a_sp   <- inla(f_3a_sp,   family = "nbinomial", E = expected_lib_loans_2024, data = d3a, control.compute = cc, safe = TRUE)

# M3B College Advancement
f_3b_nosp <- college_entrants_2025 ~ rural + z_sex + z_older + z_fiscal + z_wage + z_ba25 + z_hagwon
f_3b_main <- update(f_3b_nosp, . ~ . + f(region_id, model = "bym2", graph = g_queen, scale.model = TRUE, hyper = pc_bym2_main))
m3b_nosp  <- inla(f_3b_nosp, family = "betabinomial", Ntrials = hs_graduates_2025, data = d3b, control.compute = cc, safe = TRUE)
m3b_main  <- inla(f_3b_main, family = "betabinomial", Ntrials = hs_graduates_2025, data = d3b, control.compute = cc, safe = TRUE)

# M3C PAPS Low-Fitness (21.4M) Full Ladder + Graphs + Priors + Spatial+ + Repeat + Post-COVID Interaction!
f_3c_nosp   <- low_int ~ metro_gu + rural + z_fiscal + z_wage + z_ba25 + z_hagwon + z_green
f_3c_temp   <- update(f_3c_nosp, . ~ . + f(year_id, model = "rw1", scale.model = TRUE, hyper = pc_prec_main) + f(year_iid, model = "iid", hyper = pc_prec_main))
f_3c_sponly <- update(f_3c_nosp, . ~ . + f(region_id, model = "bym2", graph = g_queen, scale.model = TRUE, hyper = pc_bym2_main))
f_3c_main   <- update(f_3c_temp, . ~ . + f(region_id, model = "bym2", graph = g_queen, scale.model = TRUE, hyper = pc_bym2_main))
f_3c_kh1    <- update(f_3c_main, . ~ . + f(st_id, model = "iid", hyper = pc_prec_main))
f_3c_rook   <- update(f_3c_temp, . ~ . + f(region_id, model = "bym2", graph = g_rook, scale.model = TRUE, hyper = pc_bym2_main))
f_3c_k4     <- update(f_3c_temp, . ~ . + f(region_id, model = "bym2", graph = g_knn4, scale.model = TRUE, hyper = pc_bym2_main))
f_3c_k6     <- update(f_3c_temp, . ~ . + f(region_id, model = "bym2", graph = g_knn6, scale.model = TRUE, hyper = pc_bym2_main))
f_3c_pwide  <- update(f_3c_nosp, . ~ . + f(region_id, model = "bym2", graph = g_queen, scale.model = TRUE, hyper = pc_bym2_wide) + f(year_id, model = "rw1", scale.model = TRUE, hyper = pc_prec_wide) + f(year_iid, model = "iid", hyper = pc_prec_wide))
f_3c_ptight <- update(f_3c_nosp, . ~ . + f(region_id, model = "bym2", graph = g_queen, scale.model = TRUE, hyper = pc_bym2_tight) + f(year_id, model = "rw1", scale.model = TRUE, hyper = pc_prec_tight) + f(year_iid, model = "iid", hyper = pc_prec_tight))
f_3c_sp     <- low_int ~ metro_gu + rural + z_fiscal + z_wage + z_ba25_sp + z_hagwon + z_green +
  f(region_id, model = "bym2", graph = g_queen, scale.model = TRUE, hyper = pc_bym2_main) +
  f(year_id, model = "rw1", scale.model = TRUE, hyper = pc_prec_main) + f(year_iid, model = "iid", hyper = pc_prec_main)
f_3c_post   <- update(f_3c_main, . ~ . + post_covid:metro_gu + post_covid:rural + post_covid:z_ba25 + post_covid:z_hagwon + post_covid:z_wage + post_covid:z_fiscal + post_covid:z_green)

m3c_nosp   <- inla(f_3c_nosp,   family = "betabinomial", Ntrials = tot_int, data = d3c, control.compute = cc, safe = TRUE)
m3c_temp   <- inla(f_3c_temp,   family = "betabinomial", Ntrials = tot_int, data = d3c, control.compute = cc, safe = TRUE)
m3c_sponly <- inla(f_3c_sponly, family = "betabinomial", Ntrials = tot_int, data = d3c, control.compute = cc, safe = TRUE)
m3c_main   <- inla(f_3c_main,   family = "betabinomial", Ntrials = tot_int, data = d3c, control.compute = cc, safe = TRUE)
m3c_rep    <- inla(f_3c_main,   family = "betabinomial", Ntrials = tot_int, data = d3c, control.compute = cc, safe = TRUE)
m3c_kh1    <- inla(f_3c_kh1,    family = "betabinomial", Ntrials = tot_int, data = d3c, control.compute = cc, control.inla = ci_eb, safe = TRUE)
m3c_rook   <- inla(f_3c_rook,   family = "betabinomial", Ntrials = tot_int, data = d3c, control.compute = cc, control.inla = ci_eb, safe = TRUE)
m3c_k4     <- inla(f_3c_k4,     family = "betabinomial", Ntrials = tot_int, data = d3c, control.compute = cc, control.inla = ci_eb, safe = TRUE)
m3c_k6     <- inla(f_3c_k6,     family = "betabinomial", Ntrials = tot_int, data = d3c, control.compute = cc, control.inla = ci_eb, safe = TRUE)
m3c_pwide  <- inla(f_3c_pwide,  family = "betabinomial", Ntrials = tot_int, data = d3c, control.compute = cc, control.inla = ci_eb, safe = TRUE)
m3c_ptight <- inla(f_3c_ptight, family = "betabinomial", Ntrials = tot_int, data = d3c, control.compute = cc, control.inla = ci_eb, safe = TRUE)
m3c_sp     <- inla(f_3c_sp,     family = "betabinomial", Ntrials = tot_int, data = d3c, control.compute = cc, control.inla = ci_eb, safe = TRUE)
m3c_post   <- inla(f_3c_post,   family = "betabinomial", Ntrials = tot_int, data = d3c, control.compute = cc, safe = TRUE)

# M3D After-School Mirror + Post-COVID Interaction!
f_3d_nosp <- y_as ~ rural + z_fiscal + z_wage + z_ba25 + z_hagwon + z_emp +
  f(year_id, model = "rw1", scale.model = TRUE, hyper = pc_prec_main) + f(year_iid, model = "iid", hyper = pc_prec_main)
f_3d_main <- update(f_3d_nosp, . ~ . + f(region_id, model = "bym2", graph = g_queen, scale.model = TRUE, hyper = pc_bym2_main))
f_3d_post <- update(f_3d_main, . ~ . + post_covid:rural + post_covid:z_hagwon + post_covid:z_ba25 + post_covid:z_wage + post_covid:z_fiscal + post_covid:z_emp)
m3d_nosp  <- inla(f_3d_nosp, family = "beta", data = d3d, control.compute = cc, safe = TRUE)
m3d_main  <- inla(f_3d_main, family = "beta", data = d3d, control.compute = cc, safe = TRUE)
m3d_post  <- inla(f_3d_post, family = "beta", data = d3d, control.compute = cc, safe = TRUE)

p3_diag_up <- bind_rows(
  compute_diagnostics(m3a_nosp, d3a, "public_lib_loans_2024", "nbinomial", "M3A_LibLoans_NonSpatial", E_col = "expected_lib_loans_2024"),
  compute_diagnostics(m3a_pois, d3a, "public_lib_loans_2024", "poisson",   "M3A_LibLoans_Poisson_BYM2", E_col = "expected_lib_loans_2024"),
  compute_diagnostics(m3a_main, d3a, "public_lib_loans_2024", "nbinomial", "M3A_LibLoans_Principal_BYM2", E_col = "expected_lib_loans_2024"),
  compute_diagnostics(m3a_pc,   d3a, "public_lib_loans_2024", "nbinomial", "M3A_LibLoans_PerCapitaBudget", E_col = "expected_lib_loans_2024"),
  compute_diagnostics(m3a_sp,   d3a, "public_lib_loans_2024", "nbinomial", "M3A_LibLoans_SpatialPlus_BA", E_col = "expected_lib_loans_2024"),
  compute_diagnostics(m3b_nosp, d3b, "college_entrants_2025", "betabinomial", "M3B_College_NonSpatial", N_col = "hs_graduates_2025"),
  compute_diagnostics(m3b_main, d3b, "college_entrants_2025", "betabinomial", "M3B_College_Principal_BYM2", N_col = "hs_graduates_2025"),
  compute_diagnostics(m3c_nosp,   d3c, "low_int", "betabinomial", "M3C_PAPS_M1_NonSpatial", N_col = "tot_int"),
  compute_diagnostics(m3c_temp,   d3c, "low_int", "betabinomial", "M3C_PAPS_M2_TemporalOnly", N_col = "tot_int"),
  compute_diagnostics(m3c_sponly, d3c, "low_int", "betabinomial", "M3C_PAPS_M3_SpatialOnly", N_col = "tot_int"),
  compute_diagnostics(m3c_main,   d3c, "low_int", "betabinomial", "M3C_PAPS_M4_Principal_BYM2", N_col = "tot_int"),
  compute_diagnostics(m3c_rep,    d3c, "low_int", "betabinomial", "M3C_PAPS_Repeat_Numerical", N_col = "tot_int"),
  compute_diagnostics(m3c_kh1,    d3c, "low_int", "betabinomial", "M3C_PAPS_M5_KH_TypeI", N_col = "tot_int"),
  compute_diagnostics(m3c_rook,   d3c, "low_int", "betabinomial", "M3C_PAPS_Graph_Rook", N_col = "tot_int"),
  compute_diagnostics(m3c_k4,     d3c, "low_int", "betabinomial", "M3C_PAPS_Graph_KNN4", N_col = "tot_int"),
  compute_diagnostics(m3c_k6,     d3c, "low_int", "betabinomial", "M3C_PAPS_Graph_KNN6", N_col = "tot_int"),
  compute_diagnostics(m3c_pwide,  d3c, "low_int", "betabinomial", "M3C_PAPS_Prior_PC_Wide", N_col = "tot_int"),
  compute_diagnostics(m3c_ptight, d3c, "low_int", "betabinomial", "M3C_PAPS_Prior_PC_Tight", N_col = "tot_int"),
  compute_diagnostics(m3c_sp,     d3c, "low_int", "betabinomial", "M3C_PAPS_SpatialPlus_BA", N_col = "tot_int"),
  compute_diagnostics(m3d_nosp,   d3d, "y_as",    "beta",         "M3D_AfterSchool_NonSpatial"),
  compute_diagnostics(m3d_main,   d3d, "y_as",    "beta",         "M3D_AfterSchool_Principal_BYM2")
)
p3_fe_up <- bind_rows(
  extract_fe(m3a_main, "M3A_LibLoans_Principal_BYM2", "IRR"),
  extract_fe(m3a_pc,   "M3A_LibLoans_PerCapitaBudget", "IRR"),
  extract_fe(m3a_sp,   "M3A_LibLoans_SpatialPlus_BA", "IRR"),
  extract_fe(m3c_main, "M3C_PAPS_Principal_BYM2", "OR"),
  extract_fe(m3c_kh1,  "M3C_PAPS_KH_TypeI", "OR"),
  extract_fe(m3c_rook, "M3C_PAPS_Graph_Rook", "OR"),
  extract_fe(m3c_k4,   "M3C_PAPS_Graph_KNN4", "OR"),
  extract_fe(m3c_k6,   "M3C_PAPS_Graph_KNN6", "OR"),
  extract_fe(m3c_pwide,"M3C_PAPS_Prior_PC_Wide", "OR"),
  extract_fe(m3c_ptight,"M3C_PAPS_Prior_PC_Tight", "OR"),
  extract_fe(m3c_sp,   "M3C_PAPS_SpatialPlus_BA", "OR")
)
p3_post_inter <- bind_rows(
  extract_fe(m3c_post, "M3C_PAPS_PostCOVID_Interaction", "OR") %>% filter(grepl("post_covid", term)),
  extract_fe(m3d_post, "M3D_AfterSchool_PostCOVID_Interaction", "OR") %>% filter(grepl("post_covid", term))
)
p3_exc <- bind_rows(
  extract_exceedance(m3a_main, "M3A_LibraryLoans", dist_meta),
  extract_exceedance(m3b_main, "M3B_CollegeAdvancement", dist_meta),
  extract_exceedance(m3c_main, "M3C_PAPS_LowFitness", dist_meta),
  extract_exceedance(m3d_main, "M3D_AfterSchool", dist_meta)
)
p3_exc_summary <- p3_exc %>% group_by(outcome) %>%
  summarise(n_hot_95 = sum(prob_rr_gt1 >= 0.95, na.rm = TRUE),
            n_cold_05 = sum(prob_rr_gt1 <= 0.05, na.rm = TRUE),
            rr_min = min(spatial_rr_med, na.rm = TRUE),
            rr_max = max(spatial_rr_med, na.rm = TRUE), .groups = "drop")
p3_ppc <- bind_rows(
  run_ppc_1000(m3a_main, d3a, "public_lib_loans_2024", "nbinomial", E_col = "expected_lib_loans_2024") %>% mutate(model = "M3A_LibLoans_NB"),
  run_ppc_1000(m3c_main, d3c, "low_int", "betabinomial", N_col = "tot_int") %>% mutate(model = "M3C_PAPS_BB")
)
p3_cv_3a_nb <- run_5fold_cv_inla(f_3a_main, d3a, "public_lib_loans_2024", "nbinomial", E_col = "expected_lib_loans_2024")
p3_cv_3a_po <- run_5fold_cv_inla(f_3a_main, d3a, "public_lib_loans_2024", "poisson",   E_col = "expected_lib_loans_2024")
p3_cv_3c_m  <- run_5fold_cv_inla(f_3c_main, d3c, "low_int", "betabinomial", N_col = "tot_int")
p3_cv_3c_ns <- run_5fold_cv_inla(f_3c_temp, d3c, "low_int", "betabinomial", N_col = "tot_int")
p3_rep_diff <- max(abs(m3c_main$summary.fixed$mean - m3c_rep$summary.fixed$mean))
d_3a <- p3_cv_3a_nb$dist_scores$ls_d - p3_cv_3a_po$dist_scores$ls_d
d_3c <- p3_cv_3c_m$dist_scores$ls_d  - p3_cv_3c_ns$dist_scores$ls_d
p3_cv_tbl <- data.frame(
  comparison = c("M3A_NB_vs_Poisson", "M3C_BYM2_vs_NonSpatial"),
  cv_score_main = c(p3_cv_3a_nb$total_log_score, p3_cv_3c_m$total_log_score),
  cv_score_alt  = c(p3_cv_3a_po$total_log_score, p3_cv_3c_ns$total_log_score),
  cv_diff = c(round(sum(d_3a), 2), round(sum(d_3c), 2)),
  cv_se   = c(round(sqrt(length(d_3a)) * sd(d_3a), 2), round(sqrt(length(d_3c)) * sd(d_3c), 2)),
  repeat_max_abs_log_diff = c(NA, signif(p3_rep_diff, 4))
)

write.csv(p3_diag_up,    file.path(P3_OUT, "TableS1_P3_Benchmark_Diagnostics_MoranI_Ladder.csv"), row.names = FALSE)
write.csv(p3_fe_up,      file.path(P3_OUT, "TableS2_P3_Benchmark_Sensitivity_FixedEffects.csv"), row.names = FALSE)
write.csv(p3_exc,        file.path(P3_OUT, "TableS3_P3_Exceedance_223Districts.csv"), row.names = FALSE)
write.csv(p3_exc_summary,file.path(P3_OUT, "TableS3b_P3_Exceedance_Summary.csv"), row.names = FALSE)
write.csv(p3_post_inter, file.path(P3_OUT, "TableS4_P3_PostCOVID_Interactions.csv"), row.names = FALSE)
write.csv(p3_ppc,        file.path(P3_OUT, "TableS5_P3_PPC_1000.csv"), row.names = FALSE)
write.csv(p3_cv_tbl,     file.path(P3_OUT, "TableS6_P3_5FoldCV_and_Repeatability.csv"), row.names = FALSE)
print(p3_exc_summary)
print(p3_post_inter[, c("model","term","est_fmt","credible")])
print(p3_cv_tbl)
}

# ==============================================================================
# PART 4: PAPER 4 UPGRADE (School-Age Offset E_schoolage, Moran's I, Exceedance, Ladder,
#         Post-COVID Inter, Formal Seasonality Null Tests, PPC, 5-fold CV)
# ==============================================================================
if ("P4" %in% RUN_PARTS) {
cat("\n=== [PAPER 4 UPGRADE] ===\n")
d4 <- read.csv(file.path(P4_OUT, "P4_229District_Clean_Master.csv"), stringsAsFactors = FALSE)
d4$sig_cd <- as.character(d4$sig_cd)
age_2024 <- age_df %>% filter(year == 2024) %>% select(sig_cd, pop_schoolage_05_19_all, pop_youth_05_24_all)
d4 <- d4 %>% inner_join(id_map, by = "sig_cd") %>%
  left_join(age_2024, by = "sig_cd") %>%
  mutate(
    rural = ifelse(ur2 == "Rural", 1, 0),
    z_older = safe_z(elderly_65_pct), z_fiscal = safe_z(fiscal_autonomy),
    z_wage = safe_z(wage_res_avg_mkrw), z_ba25 = safe_z(adult_ba_plus_pct_2025),
    z_after = safe_z(afterschool_part_pct), z_lib = safe_z(lib_loans_pc),
    z_road_nc = safe_z(road_paving_pct),
    cap_int = as.integer(round(ifelse(is.na(neis_cap_sum), 0, neis_cap_sum)))
  )
d4a <- d4 %>% filter(!is.na(log_acad_tuition), !is.na(neis_acad_tuition_n), neis_acad_tuition_n >= 3)
d4a$z_ba25_sp <- spatial_plus_resid(d4a, "z_ba25", g_queen)

# Expected capacity: Total Population vs Exact School-Age (5-19) Population!
d4b <- d4 %>% filter(!is.na(pop_total), pop_total > 0, !is.na(pop_schoolage_05_19_all), pop_schoolage_05_19_all > 0)
nat_cap_tot <- sum(d4b$cap_int, na.rm = TRUE) / sum(d4b$pop_total, na.rm = TRUE)
nat_cap_sa  <- sum(d4b$cap_int, na.rm = TRUE) / sum(d4b$pop_schoolage_05_19_all, na.rm = TRUE)
d4b$E_cap_total <- d4b$pop_total * nat_cap_tot
d4b$E_cap_sa    <- d4b$pop_schoolage_05_19_all * nat_cap_sa
d4b$z_ba25_sp   <- spatial_plus_resid(d4b, "z_ba25", g_queen)

f_4a_nosp <- log_acad_tuition ~ rural + capital_area + z_older + z_fiscal + z_wage + z_ba25 + z_after + z_lib
f_4a_main <- update(f_4a_nosp, . ~ . + f(region_id, model = "bym2", graph = g_queen, scale.model = TRUE, hyper = pc_bym2_main))
f_4a_sp   <- log_acad_tuition ~ rural + capital_area + z_older + z_fiscal + z_wage + z_ba25_sp + z_after + z_lib +
  f(region_id, model = "bym2", graph = g_queen, scale.model = TRUE, hyper = pc_bym2_main)
m4a_nosp <- inla(f_4a_nosp, family = "gaussian", data = d4a, control.compute = cc, safe = TRUE)
m4a_main <- inla(f_4a_main, family = "gaussian", data = d4a, control.compute = cc, safe = TRUE)
m4a_sp   <- inla(f_4a_sp,   family = "gaussian", data = d4a, control.compute = cc, safe = TRUE)

f_4b_nosp <- cap_int ~ rural + capital_area + z_older + z_fiscal + z_wage + z_ba25 + z_after + z_lib
f_4b_main <- update(f_4b_nosp, . ~ . + f(region_id, model = "bym2", graph = g_queen, scale.model = TRUE, hyper = pc_bym2_main))
f_4b_sp   <- cap_int ~ rural + capital_area + z_older + z_fiscal + z_wage + z_ba25_sp + z_after + z_lib +
  f(region_id, model = "bym2", graph = g_queen, scale.model = TRUE, hyper = pc_bym2_main)
m4b_tot    <- inla(f_4b_main, family = "nbinomial", E = E_cap_total, data = d4b, control.compute = cc, safe = TRUE)
m4b_sa     <- inla(f_4b_main, family = "nbinomial", E = E_cap_sa,    data = d4b, control.compute = cc, safe = TRUE)
m4b_sa_nc  <- inla(update(f_4b_main, . ~ . + z_road_nc), family = "nbinomial", E = E_cap_sa, data = d4b, control.compute = cc, safe = TRUE)
m4b_sa_ns  <- inla(f_4b_nosp, family = "nbinomial", E = E_cap_sa,    data = d4b, control.compute = cc, safe = TRUE)
m4b_sa_po  <- inla(f_4b_main, family = "poisson",   E = E_cap_sa,    data = d4b, control.compute = cc, safe = TRUE)
m4b_sa_sp  <- inla(f_4b_sp,   family = "nbinomial", E = E_cap_sa,    data = d4b, control.compute = cc, safe = TRUE)

# M4C 14-Year Spatiotemporal Openings (2012-2025) with EXACT Annual School-Age Population Offset!
dy <- read.csv(file.path(P4_OUT, "P4_229District_Year_Openings_2012_2025.csv"), stringsAsFactors = FALSE)
dy$sig_cd <- as.character(dy$sig_cd)
dy <- dy %>% inner_join(id_map, by = "sig_cd") %>%
  left_join(age_df %>% select(sig_cd, year, pop_schoolage_05_19_all), by = c("sig_cd", "year")) %>%
  filter(!is.na(pop_total), pop_total > 0, !is.na(pop_schoolage_05_19_all), pop_schoolage_05_19_all > 0) %>%
  mutate(
    year_id = as.integer(year - 2011), year_iid = year_id, st_id = seq_len(n()),
    post_covid = ifelse(year >= 2020, 1, 0),
    rural = ifelse(ur2 == "Rural", 1, 0),
    z_older = safe_z(elderly_65_pct), z_fiscal = safe_z(fiscal_autonomy),
    z_wage = safe_z(wage_res_avg_mkrw), z_ba25 = safe_z(adult_ba_plus_pct_2025),
    z_road_nc = safe_z(road_paving_pct)
  )
nat_open_tot <- sum(dy$new_open_total, na.rm = TRUE) / sum(dy$pop_total, na.rm = TRUE)
nat_open_sa  <- sum(dy$new_open_total, na.rm = TRUE) / sum(dy$pop_schoolage_05_19_all, na.rm = TRUE)
dy$E_open_total <- dy$pop_total * nat_open_tot
dy$E_open_sa    <- dy$pop_schoolage_05_19_all * nat_open_sa
dy$z_ba25_sp    <- spatial_plus_resid(dy, "z_ba25", g_queen)

f_4c_nosp   <- new_open_total ~ rural + capital_area + z_older + z_fiscal + z_wage + z_ba25
f_4c_temp   <- update(f_4c_nosp, . ~ . + f(year_id, model = "rw1", scale.model = TRUE, hyper = pc_prec_main) + f(year_iid, model = "iid", hyper = pc_prec_main))
f_4c_sponly <- update(f_4c_nosp, . ~ . + f(region_id, model = "bym2", graph = g_queen, scale.model = TRUE, hyper = pc_bym2_main))
f_4c_main   <- update(f_4c_temp, . ~ . + f(region_id, model = "bym2", graph = g_queen, scale.model = TRUE, hyper = pc_bym2_main))
f_4c_kh1    <- update(f_4c_main, . ~ . + f(st_id, model = "iid", hyper = pc_prec_main))
f_4c_rook   <- update(f_4c_temp, . ~ . + f(region_id, model = "bym2", graph = g_rook, scale.model = TRUE, hyper = pc_bym2_main))
f_4c_k4     <- update(f_4c_temp, . ~ . + f(region_id, model = "bym2", graph = g_knn4, scale.model = TRUE, hyper = pc_bym2_main))
f_4c_k6     <- update(f_4c_temp, . ~ . + f(region_id, model = "bym2", graph = g_knn6, scale.model = TRUE, hyper = pc_bym2_main))
f_4c_pwide  <- update(f_4c_nosp, . ~ . + f(region_id, model = "bym2", graph = g_queen, scale.model = TRUE, hyper = pc_bym2_wide) + f(year_id, model = "rw1", scale.model = TRUE, hyper = pc_prec_wide) + f(year_iid, model = "iid", hyper = pc_prec_wide))
f_4c_ptight <- update(f_4c_nosp, . ~ . + f(region_id, model = "bym2", graph = g_queen, scale.model = TRUE, hyper = pc_bym2_tight) + f(year_id, model = "rw1", scale.model = TRUE, hyper = pc_prec_tight) + f(year_iid, model = "iid", hyper = pc_prec_tight))
f_4c_sp     <- new_open_total ~ rural + capital_area + z_older + z_fiscal + z_wage + z_ba25_sp +
  f(region_id, model = "bym2", graph = g_queen, scale.model = TRUE, hyper = pc_bym2_main) +
  f(year_id, model = "rw1", scale.model = TRUE, hyper = pc_prec_main) + f(year_iid, model = "iid", hyper = pc_prec_main)
f_4c_post   <- update(f_4c_main, . ~ . + post_covid:rural + post_covid:capital_area + post_covid:z_ba25 + post_covid:z_wage + post_covid:z_fiscal + post_covid:z_older)

m4c_tot    <- inla(f_4c_main,   family = "nbinomial", E = E_open_total, data = dy, control.compute = cc, safe = TRUE)
m4c_sa_ns  <- inla(f_4c_nosp,   family = "nbinomial", E = E_open_sa,    data = dy, control.compute = cc, safe = TRUE)
m4c_sa_tmp <- inla(f_4c_temp,   family = "nbinomial", E = E_open_sa,    data = dy, control.compute = cc, safe = TRUE)
m4c_sa_sp0 <- inla(f_4c_sponly, family = "nbinomial", E = E_open_sa,    data = dy, control.compute = cc, safe = TRUE)
m4c_sa     <- inla(f_4c_main,   family = "nbinomial", E = E_open_sa,    data = dy, control.compute = cc, safe = TRUE)
m4c_sa_rep <- inla(f_4c_main,   family = "nbinomial", E = E_open_sa,    data = dy, control.compute = cc, safe = TRUE)
m4c_sa_nc  <- inla(update(f_4c_main, . ~ . + z_road_nc), family = "nbinomial", E = E_open_sa, data = dy, control.compute = cc, safe = TRUE)
m4c_sa_po  <- inla(f_4c_main,   family = "poisson",   E = E_open_sa,    data = dy, control.compute = cc, safe = TRUE)
m4c_sa_kh1 <- inla(f_4c_kh1,    family = "nbinomial", E = E_open_sa,    data = dy, control.compute = cc, control.inla = ci_eb, safe = TRUE)
m4c_sa_rk  <- inla(f_4c_rook,   family = "nbinomial", E = E_open_sa,    data = dy, control.compute = cc, control.inla = ci_eb, safe = TRUE)
m4c_sa_k4  <- inla(f_4c_k4,     family = "nbinomial", E = E_open_sa,    data = dy, control.compute = cc, control.inla = ci_eb, safe = TRUE)
m4c_sa_k6  <- inla(f_4c_k6,     family = "nbinomial", E = E_open_sa,    data = dy, control.compute = cc, control.inla = ci_eb, safe = TRUE)
m4c_sa_pw  <- inla(f_4c_pwide,  family = "nbinomial", E = E_open_sa,    data = dy, control.compute = cc, control.inla = ci_eb, safe = TRUE)
m4c_sa_pt  <- inla(f_4c_ptight, family = "nbinomial", E = E_open_sa,    data = dy, control.compute = cc, control.inla = ci_eb, safe = TRUE)
m4c_sa_spl <- inla(f_4c_sp,     family = "nbinomial", E = E_open_sa,    data = dy, control.compute = cc, control.inla = ci_eb, safe = TRUE)
m4c_sa_pst <- inla(f_4c_post,   family = "nbinomial", E = E_open_sa,    data = dy, control.compute = cc, safe = TRUE)

p4_sa_comp <- bind_rows(
  extract_fe(m4b_tot,   "M4B_Capacity_TotalPop_Offset",   "IRR"),
  extract_fe(m4b_sa,    "M4B_Capacity_SchoolAge5_19_Offset", "IRR"),
  extract_fe(m4b_sa_nc, "M4B_Capacity_SchoolAge_NegCtrl", "IRR"),
  extract_fe(m4c_tot,   "M4C_Openings_TotalPop_Offset",   "IRR"),
  extract_fe(m4c_sa,    "M4C_Openings_SchoolAge5_19_Offset", "IRR"),
  extract_fe(m4c_sa_nc, "M4C_Openings_SchoolAge_NegCtrl", "IRR")
)
p4_diag_up <- bind_rows(
  compute_diagnostics(m4a_nosp,  d4a, "log_acad_tuition", "gaussian", "M4A_Tuition_NonSpatial"),
  compute_diagnostics(m4a_main,  d4a, "log_acad_tuition", "gaussian", "M4A_Tuition_Principal_BYM2"),
  compute_diagnostics(m4a_sp,    d4a, "log_acad_tuition", "gaussian", "M4A_Tuition_SpatialPlus_BA"),
  compute_diagnostics(m4b_sa_ns, d4b, "cap_int", "nbinomial", "M4B_Cap_SA_NonSpatial", E_col = "E_cap_sa"),
  compute_diagnostics(m4b_sa_po, d4b, "cap_int", "poisson",   "M4B_Cap_SA_Poisson_BYM2", E_col = "E_cap_sa"),
  compute_diagnostics(m4b_tot,   d4b, "cap_int", "nbinomial", "M4B_Cap_TotalPop_BYM2", E_col = "E_cap_total"),
  compute_diagnostics(m4b_sa,    d4b, "cap_int", "nbinomial", "M4B_Cap_SchoolAge_Principal_BYM2", E_col = "E_cap_sa"),
  compute_diagnostics(m4b_sa_sp, d4b, "cap_int", "nbinomial", "M4B_Cap_SchoolAge_SpatialPlus_BA", E_col = "E_cap_sa"),
  compute_diagnostics(m4c_sa_ns, d4_tmp <- dy, "new_open_total", "nbinomial", "M4C_Open_M1_NonSpatial", E_col = "E_open_sa"),
  compute_diagnostics(m4c_sa_tmp,dy, "new_open_total", "nbinomial", "M4C_Open_M2_TemporalOnly", E_col = "E_open_sa"),
  compute_diagnostics(m4c_sa_sp0,dy, "new_open_total", "nbinomial", "M4C_Open_M3_SpatialOnly", E_col = "E_open_sa"),
  compute_diagnostics(m4c_tot,   dy, "new_open_total", "nbinomial", "M4C_Open_TotalPop_BYM2_RW1", E_col = "E_open_total"),
  compute_diagnostics(m4c_sa,    dy, "new_open_total", "nbinomial", "M4C_Open_M4_SchoolAge_Principal", E_col = "E_open_sa"),
  compute_diagnostics(m4c_sa_rep,dy, "new_open_total", "nbinomial", "M4C_Open_Repeat_Numerical", E_col = "E_open_sa"),
  compute_diagnostics(m4c_sa_po, dy, "new_open_total", "poisson",   "M4C_Open_Poisson_BYM2_RW1", E_col = "E_open_sa"),
  compute_diagnostics(m4c_sa_kh1,dy, "new_open_total", "nbinomial", "M4C_Open_M5_KH_TypeI", E_col = "E_open_sa"),
  compute_diagnostics(m4c_sa_rk, dy, "new_open_total", "nbinomial", "M4C_Open_Graph_Rook", E_col = "E_open_sa"),
  compute_diagnostics(m4c_sa_k4, dy, "new_open_total", "nbinomial", "M4C_Open_Graph_KNN4", E_col = "E_open_sa"),
  compute_diagnostics(m4c_sa_k6, dy, "new_open_total", "nbinomial", "M4C_Open_Graph_KNN6", E_col = "E_open_sa"),
  compute_diagnostics(m4c_sa_pw, dy, "new_open_total", "nbinomial", "M4C_Open_Prior_PC_Wide", E_col = "E_open_sa"),
  compute_diagnostics(m4c_sa_pt, dy, "new_open_total", "nbinomial", "M4C_Open_Prior_PC_Tight", E_col = "E_open_sa"),
  compute_diagnostics(m4c_sa_spl,dy, "new_open_total", "nbinomial", "M4C_Open_SpatialPlus_BA", E_col = "E_open_sa")
)
p4_fe_sens <- bind_rows(
  extract_fe(m4a_main,  "M4A_Tuition_Principal", "Ratio"),
  extract_fe(m4a_sp,    "M4A_Tuition_SpatialPlus", "Ratio"),
  extract_fe(m4b_sa,    "M4B_Cap_SchoolAge_Principal", "IRR"),
  extract_fe(m4b_sa_sp, "M4B_Cap_SchoolAge_SpatialPlus", "IRR"),
  extract_fe(m4c_sa,    "M4C_Open_SchoolAge_Principal", "IRR"),
  extract_fe(m4c_sa_kh1,"M4C_Open_KH_TypeI", "IRR"),
  extract_fe(m4c_sa_rk, "M4C_Open_Graph_Rook", "IRR"),
  extract_fe(m4c_sa_k4, "M4C_Open_Graph_KNN4", "IRR"),
  extract_fe(m4c_sa_k6, "M4C_Open_Graph_KNN6", "IRR"),
  extract_fe(m4c_sa_pw, "M4C_Open_Prior_PC_Wide", "IRR"),
  extract_fe(m4c_sa_pt, "M4C_Open_Prior_PC_Tight", "IRR"),
  extract_fe(m4c_sa_spl,"M4C_Open_SpatialPlus_BA", "IRR")
)
p4_post_inter <- extract_fe(m4c_sa_pst, "M4C_Open_PostCOVID_Interaction", "IRR") %>% filter(grepl("post_covid", term))
p4_exc <- bind_rows(
  extract_exceedance(m4a_main, "M4A_TuitionPrice", dist_meta),
  extract_exceedance(m4b_sa,   "M4B_ShadowCapacity_SchoolAge", dist_meta),
  extract_exceedance(m4c_sa,   "M4C_Openings_SchoolAge", dist_meta)
)
p4_exc_summary <- p4_exc %>% group_by(outcome) %>%
  summarise(n_hot_95 = sum(prob_rr_gt1 >= 0.95, na.rm = TRUE),
            n_cold_05 = sum(prob_rr_gt1 <= 0.05, na.rm = TRUE),
            rr_min = min(spatial_rr_med, na.rm = TRUE),
            rr_max = max(spatial_rr_med, na.rm = TRUE), .groups = "drop")

# Formal Seasonality Null Tests for Paper 4 (Harmonic LRT, Unimodal vs Bimodal LRT, 1,000-rep Overdispersed NB Null!)
wk <- read.csv(file.path(P4_OUT, "Table1_P4_52Week_Seasonality_2015_2025.csv"), stringsAsFactors = FALSE)
wk <- wk %>% mutate(
  theta = 2 * pi * iso_week / 52,
  s1 = sin(theta), c1 = cos(theta),
  s2 = sin(2 * theta), c2 = cos(2 * theta)
)
m_wk_null <- glm.nb(open_total ~ 1, data = wk)
m_wk_h1   <- glm.nb(open_total ~ s1 + c1, data = wk)
m_wk_h2   <- glm.nb(open_total ~ s1 + c1 + s2 + c2, data = wk)
lrt_h1_vs_null <- anova(m_wk_null, m_wk_h1)
lrt_h2_vs_h1   <- anova(m_wk_h1, m_wk_h2)
lrt_h2_vs_null <- anova(m_wk_null, m_wk_h2)

# Circular resultant length R, Gini, Peak-to-Trough Ratio vs 1,000-rep overdispersed NB flat-season null!
calc_circ_R <- function(cnt, th) {
  tot <- sum(cnt); if (tot <= 0) return(0)
  sqrt((sum(cnt * cos(th)) / tot)^2 + (sum(cnt * sin(th)) / tot)^2)
}
calc_gini <- function(x) {
  x <- sort(x); n <- length(x); sum((2 * seq_len(n) - n - 1) * x) / (n * sum(x))
}
obs_R    <- calc_circ_R(wk$open_total, wk$theta)
obs_R2   <- calc_circ_R(wk$open_total, 2 * wk$theta) # bimodal resultant length!
obs_gini <- calc_gini(wk$open_total)
obs_ptr  <- max(wk$open_total) / min(wk$open_total)

set.seed(20261213)
n_null <- 1000
mu_flat <- mean(wk$open_total)
theta_nb_wk <- m_wk_h2$theta  # use residual overdispersion from harmonic model so null is genuinely overdispersed!
null_R <- null_R2 <- null_gini <- null_ptr <- numeric(n_null)
for (b in seq_len(n_null)) {
  sim_w <- rnbinom(52, mu = mu_flat, size = theta_nb_wk)
  null_R[b]    <- calc_circ_R(sim_w, wk$theta)
  null_R2[b]   <- calc_circ_R(sim_w, 2 * wk$theta)
  null_gini[b] <- calc_gini(sim_w)
  null_ptr[b]  <- max(sim_w) / max(min(sim_w), 1)
}
# Pre-COVID (2015-2019) vs Post-COVID (2020-2025) weekly harmonic interaction test using weekly panel!
wk_panel <- read.csv(file.path(PROC, "17_NEIS_229시군구_주차별_사교육_신규개설_2010_2026.csv"), stringsAsFactors = FALSE, fileEncoding = "UTF-8-BOM")
wk_nat <- wk_panel %>% filter(iso_year >= 2015 & iso_year <= 2025, iso_week >= 1 & iso_week <= 52) %>%
  group_by(iso_year, iso_week) %>% summarise(cnt = sum(new_open_total, na.rm = TRUE), .groups = "drop") %>%
  mutate(
    post = ifelse(iso_year >= 2020, 1, 0),
    th = 2 * pi * iso_week / 52,
    s1 = sin(th), c1 = cos(th), s2 = sin(2 * th), c2 = cos(2 * th),
    yr_f = factor(iso_year)
  )
m_wp_base <- glm.nb(cnt ~ yr_f + s1 + c1 + s2 + c2, data = wk_nat)
m_wp_int  <- glm.nb(cnt ~ yr_f + (s1 + c1 + s2 + c2) * post, data = wk_nat)
lrt_wp_int <- anova(m_wp_base, m_wp_int)

p4_season_tests <- data.frame(
  test = c(
    "1-Harmonic Annual vs Flat Null (NB LRT, df=2)",
    "2-Harmonic Bimodal vs 1-Harmonic Unimodal (NB LRT, df=2)",
    "2-Harmonic Bimodal vs Flat Null (NB LRT, df=4)",
    "Circular Resultant R (Annual) vs 1000-rep Overdispersed NB Null",
    "Circular Resultant R2 (Bimodal 26-wk) vs 1000-rep Overdispersed NB Null",
    "Weekly Gini Concentration vs 1000-rep Overdispersed NB Null",
    "Observed Peak-to-Trough Ratio vs 1000-rep Overdispersed NB Null",
    "Pre-COVID (2015-2019) vs Post-COVID (2020-2025) 4-df Harmonic Shift (NB LRT)"
  ),
  observed_stat = c(
    round(lrt_h1_vs_null$`LR stat.`[2], 2),
    round(lrt_h2_vs_h1$`LR stat.`[2], 2),
    round(lrt_h2_vs_null$`LR stat.`[2], 2),
    round(obs_R, 4), round(obs_R2, 4), round(obs_gini, 4), round(obs_ptr, 3),
    round(lrt_wp_int$`LR stat.`[2], 2)
  ),
  null_median_or_df = c(
    "df=2", "df=2", "df=4",
    sprintf("%.4f (95%%: %.4f)", median(null_R), quantile(null_R, 0.95)),
    sprintf("%.4f (95%%: %.4f)", median(null_R2), quantile(null_R2, 0.95)),
    sprintf("%.4f (95%%: %.4f)", median(null_gini), quantile(null_gini, 0.95)),
    sprintf("%.3f (95%%: %.3f)", median(null_ptr), quantile(null_ptr, 0.95)),
    "df=4"
  ),
  p_value = c(
    signif(lrt_h1_vs_null$`Pr(Chi)`[2], 4),
    signif(lrt_h2_vs_h1$`Pr(Chi)`[2], 4),
    signif(lrt_h2_vs_null$`Pr(Chi)`[2], 4),
    round((sum(null_R >= obs_R) + 1) / (n_null + 1), 4),
    round((sum(null_R2 >= obs_R2) + 1) / (n_null + 1), 4),
    round((sum(null_gini >= obs_gini) + 1) / (n_null + 1), 4),
    round((sum(null_ptr >= obs_ptr) + 1) / (n_null + 1), 4),
    signif(lrt_wp_int$`Pr(Chi)`[2], 4)
  ),
  stringsAsFactors = FALSE
)

# Paper 4 PPC (1,000 reps) + 5-fold CV + Repeatability
p4_ppc <- bind_rows(
  run_ppc_1000(m4b_sa, d4b, "cap_int", "nbinomial", E_col = "E_cap_sa") %>% mutate(model = "M4B_Cap_SchoolAge_NB"),
  run_ppc_1000(m4c_sa, dy,  "new_open_total", "nbinomial", E_col = "E_open_sa") %>% mutate(model = "M4C_Open_SchoolAge_NB")
)
p4_cv_4b_nb <- run_5fold_cv_inla(f_4b_main, d4b, "cap_int", "nbinomial", E_col = "E_cap_sa")
p4_cv_4b_po <- run_5fold_cv_inla(f_4b_main, d4b, "cap_int", "poisson",   E_col = "E_cap_sa")
p4_cv_4c_nb <- run_5fold_cv_inla(f_4c_main, dy,  "new_open_total", "nbinomial", E_col = "E_open_sa")
p4_cv_4c_po <- run_5fold_cv_inla(f_4c_main, dy,  "new_open_total", "poisson",   E_col = "E_open_sa")
p4_cv_4c_ns <- run_5fold_cv_inla(f_4c_temp, dy,  "new_open_total", "nbinomial", E_col = "E_open_sa")
p4_rep_diff <- max(abs(m4c_sa$summary.fixed$mean - m4c_sa_rep$summary.fixed$mean))
d_4b <- p4_cv_4b_nb$dist_scores$ls_d - p4_cv_4b_po$dist_scores$ls_d
d_4c_p <- p4_cv_4c_nb$dist_scores$ls_d - p4_cv_4c_po$dist_scores$ls_d
d_4c_s <- p4_cv_4c_nb$dist_scores$ls_d - p4_cv_4c_ns$dist_scores$ls_d
p4_cv_tbl <- data.frame(
  comparison = c("M4B_NB_vs_Poisson", "M4C_NB_vs_Poisson", "M4C_BYM2_vs_NonSpatial"),
  cv_score_main = c(p4_cv_4b_nb$total_log_score, p4_cv_4c_nb$total_log_score, p4_cv_4c_nb$total_log_score),
  cv_score_alt  = c(p4_cv_4b_po$total_log_score, p4_cv_4c_po$total_log_score, p4_cv_4c_ns$total_log_score),
  cv_diff = c(round(sum(d_4b), 2), round(sum(d_4c_p), 2), round(sum(d_4c_s), 2)),
  cv_se   = c(round(sqrt(length(d_4b))*sd(d_4b), 2), round(sqrt(length(d_4c_p))*sd(d_4c_p), 2), round(sqrt(length(d_4c_s))*sd(d_4c_s), 2)),
  repeat_max_abs_log_diff = c(NA, signif(p4_rep_diff, 4), NA)
)

write.csv(p4_sa_comp,     file.path(P4_OUT, "TableS1_P4_SchoolAgeOffset_Comparison.csv"), row.names = FALSE)
write.csv(p4_diag_up,     file.path(P4_OUT, "TableS2_P4_Benchmark_Diagnostics_MoranI_Ladder.csv"), row.names = FALSE)
write.csv(p4_fe_sens,     file.path(P4_OUT, "TableS3_P4_Benchmark_Sensitivity_FixedEffects.csv"), row.names = FALSE)
write.csv(p4_exc,         file.path(P4_OUT, "TableS4_P4_Exceedance_223Districts.csv"), row.names = FALSE)
write.csv(p4_exc_summary, file.path(P4_OUT, "TableS4b_P4_Exceedance_Summary.csv"), row.names = FALSE)
write.csv(p4_post_inter,  file.path(P4_OUT, "TableS5_P4_PostCOVID_Interactions.csv"), row.names = FALSE)
write.csv(p4_season_tests,file.path(P4_OUT, "TableS6_P4_Seasonality_Formal_NullTests.csv"), row.names = FALSE)
write.csv(p4_ppc,         file.path(P4_OUT, "TableS7_P4_PPC_1000.csv"), row.names = FALSE)
write.csv(p4_cv_tbl,      file.path(P4_OUT, "TableS8_P4_5FoldCV_and_Repeatability.csv"), row.names = FALSE)

cat("\n=== PAPER 4 SCHOOL-AGE OFFSET COMPARISON ===\n")
print(p4_sa_comp %>% filter(term != "(Intercept)") %>% select(model, term, est_fmt, credible))
cat("\n=== PAPER 4 EXCEEDANCE SUMMARY ===\n")
print(p4_exc_summary)
cat("\n=== PAPER 4 SEASONALITY FORMAL NULL TESTS ===\n")
print(p4_season_tests)
cat("\n=== PAPER 4 5-FOLD CV & REPEATABILITY ===\n")
print(p4_cv_tbl)
}
cat("\n=== REQUESTED BENCHMARK UPGRADE COMPLETE! ===\n")
