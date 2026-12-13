suppressPackageStartupMessages({
  library(INLA)
  library(sf)
  library(spdep)
  library(dplyr)
})

# STRICT CPU CONTROL (Playbook 33 §0.6 & 13 §4)
inla.setOption(num.threads = "1:1")
cat("VERIFIED INLA num.threads =", inla.getOption("num.threads"), "\n")

BASE <- Sys.getenv("SNU_CTL_BASE", ".")
PROC <- file.path(BASE, "02_Processed_Datasets")
P1_OUT <- file.path(BASE, "05_Paper1_GradeInflation_ITS_INLA", "01_결과표")
P2_OUT <- file.path(BASE, "06_Paper2_Attrition_UrbanRural_INLA", "01_결과표")
P3_OUT <- file.path(BASE, "07_Paper3_229District_LearningEquity_BYM2", "01_결과표")
dir.create(P1_OUT, showWarnings = FALSE, recursive = TRUE)
dir.create(P2_OUT, showWarnings = FALSE, recursive = TRUE)
dir.create(P3_OUT, showWarnings = FALSE, recursive = TRUE)

GPKG <- Sys.getenv("KOREA_SIGUNGU_GPKG", "data/sigungu_229.gpkg")
shp <- st_read(GPKG, quiet = TRUE)
shp$sig_cd <- as.character(shp$sigungu_cd)

# Build Queen (connected 223) AND KNN4 (all 229) spatial graphs for sensitivity!
nb_q_all <- poly2nb(shp, queen = TRUE)
conn_mask <- card(nb_q_all) > 0
shp_conn <- shp[conn_mask, ]
nb_q <- poly2nb(shp_conn, queen = TRUE)
g_queen_path <- file.path(P3_OUT, "korea_queen_223.graph")
nb2INLA(g_queen_path, nb_q)
g_queen <- inla.read.graph(g_queen_path)
lw_q <- nb2listw(nb_q, style = "W", zero.policy = TRUE)

coords_conn <- st_coordinates(st_centroid(st_geometry(shp_conn)))
nb_k4 <- knn2nb(knearneigh(coords_conn, k = 4))
nb_k4_sym <- make.sym.nb(nb_k4)
g_knn4_path <- file.path(P3_OUT, "korea_knn4_223.graph")
nb2INLA(g_knn4_path, nb_k4_sym)
g_knn4 <- inla.read.graph(g_knn4_path)

id_map <- data.frame(sig_cd = shp_conn$sig_cd, region_id = seq_len(nrow(shp_conn)), stringsAsFactors = FALSE)
pc_bym2 <- list(prec = list(prior = "pc.prec", param = c(0.5, 0.01)),
                phi  = list(prior = "pc",      param = c(0.5, 2/3)))
pc_prec <- list(prec = list(prior = "pc.prec", param = c(0.5, 0.01)))

safe_z <- function(x) {
  s <- sd(x, na.rm = TRUE)
  if (is.na(s) || s == 0) return(rep(0, length(x)))
  (x - mean(x, na.rm = TRUE)) / s
}

extract_fe <- function(fit, model_name, measure = "OR") {
  fe <- fit$summary.fixed
  data.frame(
    model = model_name,
    term = rownames(fe),
    measure = measure,
    est = round(exp(fe$mean), 3),
    cri_low = round(exp(fe$`0.025quant`), 3),
    cri_high = round(exp(fe$`0.975quant`), 3),
    log_mean = round(fe$mean, 4),
    log_sd = round(fe$sd, 4),
    credible = ifelse(fe$`0.025quant` > 0 | fe$`0.975quant` < 0, "YES", "no"),
    stringsAsFactors = FALSE
  )
}

extract_diag <- function(fit, model_name, fam, n_obs, resid_vec = NULL, lw = NULL) {
  cpo_f <- if (!is.null(fit$cpo$failure)) sum(fit$cpo$failure > 0, na.rm = TRUE) else NA
  mi <- NA; mp <- NA
  if (!is.null(resid_vec) && !is.null(lw) && length(resid_vec) == length(lw$neighbours)) {
    ok <- is.finite(resid_vec)
    if (all(ok)) {
      mt <- moran.test(resid_vec, lw, zero.policy = TRUE)
      mi <- round(as.numeric(mt$estimate[1]), 4)
      mp <- round(as.numeric(mt$p.value), 4)
    }
  }
  phi_m <- NA
  if (!is.null(fit$summary.hyperpar) && any(grepl("Phi", rownames(fit$summary.hyperpar)))) {
    phi_m <- round(fit$summary.hyperpar[grep("Phi", rownames(fit$summary.hyperpar))[1], "mean"], 3)
  }
  data.frame(
    model = model_name, family = fam, n_obs = n_obs,
    dic = round(fit$dic$dic, 1), waic = round(fit$waic$waic, 1),
    cpo_fail = cpo_f, bym2_phi = phi_m, resid_moran_I = mi, resid_moran_p = mp,
    stringsAsFactors = FALSE
  )
}

# Load Super-Master 229-district panel (2011-2025)
sup <- read.csv(file.path(PROC, "13_SUPER_MASTER_전국229시군구_교육학습사회경제_2011_2025.csv"), stringsAsFactors = FALSE)
sup$sig_cd <- as.character(sup$sig_cd)
sup <- sup %>% inner_join(id_map, by = "sig_cd")

# ==============================================================================
# PART 1: PAPER 1 — GenEd A-Grade Bayesian Spatiotemporal + Knorr-Held + Sensitivity
# ==============================================================================
cat("\n=== [PAPER 1] R-INLA GenEd A-Grade BYM2+RW1 + Sensitivity Suite ===\n")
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
    z_ba25 = safe_z(ifelse(is.na(adult_ba_plus_pct_2025), mean(adult_ba_plus_pct_2025, na.rm=TRUE), adult_ba_plus_pct_2025)),
    z_road_nc = safe_z(road_paving_pct)  # NEGATIVE CONTROL!
  )
cat("Paper 1 INLA rows:", nrow(d1), "districts:", length(unique(d1$region_id)), "\n")

f_p1_main <- y_prop ~ capital_area + rural + z_ft + z_small + z_exp + z_youth + z_fiscal + z_ba25 +
  f(region_id, model = "bym2", graph = g_queen, scale.model = TRUE, hyper = pc_bym2) +
  f(year_id, model = "rw1", scale.model = TRUE, hyper = pc_prec) +
  f(year_iid, model = "iid", hyper = pc_prec)

f_p1_kh1 <- update(f_p1_main, . ~ . + f(st_id, model = "iid", hyper = pc_prec))
f_p1_knn4 <- y_prop ~ capital_area + rural + z_ft + z_small + z_exp + z_youth + z_fiscal + z_ba25 +
  f(region_id, model = "bym2", graph = g_knn4, scale.model = TRUE, hyper = pc_bym2) +
  f(year_id, model = "rw1", scale.model = TRUE, hyper = pc_prec) +
  f(year_iid, model = "iid", hyper = pc_prec)
f_p1_nosp <- y_prop ~ capital_area + rural + z_ft + z_small + z_exp + z_youth + z_fiscal + z_ba25 +
  f(year_id, model = "rw1", scale.model = TRUE, hyper = pc_prec) +
  f(year_iid, model = "iid", hyper = pc_prec)
f_p1_nc <- update(f_p1_main, . ~ . + z_road_nc)

p1_m_main <- inla(f_p1_main, family = "beta", data = d1, control.compute = list(dic=TRUE, waic=TRUE, cpo=TRUE), safe = TRUE)
p1_m_kh1  <- inla(f_p1_kh1,  family = "beta", data = d1, control.compute = list(dic=TRUE, waic=TRUE, cpo=TRUE), safe = TRUE)
p1_m_knn4 <- inla(f_p1_knn4, family = "beta", data = d1, control.compute = list(dic=TRUE, waic=TRUE, cpo=TRUE), safe = TRUE)
p1_m_nosp <- inla(f_p1_nosp, family = "beta", data = d1, control.compute = list(dic=TRUE, waic=TRUE, cpo=TRUE), safe = TRUE)
p1_m_nc   <- inla(f_p1_nc,   family = "beta", data = d1, control.compute = list(dic=TRUE, waic=TRUE, cpo=TRUE), safe = TRUE)

p1_fe <- bind_rows(
  extract_fe(p1_m_main, "P1_Main_BYM2_RW1_Queen", "OR"),
  extract_fe(p1_m_kh1,  "P1_Sens_KH_TypeI", "OR"),
  extract_fe(p1_m_knn4, "P1_Sens_KNN4", "OR"),
  extract_fe(p1_m_nosp, "P1_Sens_NonSpatial", "OR"),
  extract_fe(p1_m_nc,   "P1_Sens_NegControl_Road", "OR")
)
p1_dg <- bind_rows(
  extract_diag(p1_m_main, "P1_Main_BYM2_RW1_Queen", "beta", nrow(d1)),
  extract_diag(p1_m_kh1,  "P1_Sens_KH_TypeI", "beta", nrow(d1)),
  extract_diag(p1_m_knn4, "P1_Sens_KNN4", "beta", nrow(d1)),
  extract_diag(p1_m_nosp, "P1_Sens_NonSpatial", "beta", nrow(d1)),
  extract_diag(p1_m_nc,   "P1_Sens_NegControl_Road", "beta", nrow(d1))
)
write.csv(p1_fe, file.path(P1_OUT, "Table4_P1_INLA_Sensitivity_FixedEffects.csv"), row.names = FALSE)
write.csv(p1_dg, file.path(P1_OUT, "Table5_P1_INLA_Diagnostics_and_ModelLadder.csv"), row.names = FALSE)
print(p1_dg)

# ==============================================================================
# PART 2: PAPER 2 — Higher-Ed Dropout & Urban-Rural Stratified BYM2+RW1 + Sensitivity
# ==============================================================================
cat("\n=== [PAPER 2] R-INLA Higher-Ed Dropout BYM2+RW1 + Urban-Rural Stratified ===\n")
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
    z_ynm = safe_z(ifelse(is.na(youth_netmig_rate), 0, youth_netmig_rate)),
    z_road_nc = safe_z(road_paving_pct)
  )
cat("Paper 2 INLA rows:", nrow(d2), "districts:", length(unique(d2$region_id)), "\n")

f_p2_main <- dropout_int ~ capital_area + rural + z_ft + z_small + z_exp + z_sfr + z_fiscal + z_ynm +
  f(region_id, model = "bym2", graph = g_queen, scale.model = TRUE, hyper = pc_bym2) +
  f(year_id, model = "rw1", scale.model = TRUE, hyper = pc_prec) +
  f(year_iid, model = "iid", hyper = pc_prec)

f_p2_inter <- update(f_p2_main, . ~ . + rural:z_exp)
f_p2_kh1   <- update(f_p2_main, . ~ . + f(st_id, model = "iid", hyper = pc_prec))
f_p2_nc    <- update(f_p2_main, . ~ . + z_road_nc)

p2_m_main  <- inla(f_p2_main,  family = "betabinomial", Ntrials = enrolled_int, data = d2, control.compute = list(dic=TRUE, waic=TRUE, cpo=TRUE), safe = TRUE)
p2_m_inter <- inla(f_p2_inter, family = "betabinomial", Ntrials = enrolled_int, data = d2, control.compute = list(dic=TRUE, waic=TRUE, cpo=TRUE), safe = TRUE)
p2_m_kh1   <- inla(f_p2_kh1,   family = "betabinomial", Ntrials = enrolled_int, data = d2, control.compute = list(dic=TRUE, waic=TRUE, cpo=TRUE), safe = TRUE)
p2_m_nc    <- inla(f_p2_nc,    family = "betabinomial", Ntrials = enrolled_int, data = d2, control.compute = list(dic=TRUE, waic=TRUE, cpo=TRUE), safe = TRUE)

p2_fe <- bind_rows(
  extract_fe(p2_m_main,  "P2_Main_Dropout_BB_BYM2_RW1", "OR"),
  extract_fe(p2_m_inter, "P2_Rural_x_Exp_Interaction", "OR"),
  extract_fe(p2_m_kh1,   "P2_Sens_KH_TypeI", "OR"),
  extract_fe(p2_m_nc,    "P2_Sens_NegControl_Road", "OR")
)
p2_dg <- bind_rows(
  extract_diag(p2_m_main,  "P2_Main_Dropout_BB_BYM2_RW1", "betabinomial", nrow(d2)),
  extract_diag(p2_m_inter, "P2_Rural_x_Exp_Interaction", "betabinomial", nrow(d2)),
  extract_diag(p2_m_kh1,   "P2_Sens_KH_TypeI", "betabinomial", nrow(d2)),
  extract_diag(p2_m_nc,    "P2_Sens_NegControl_Road", "betabinomial", nrow(d2))
)
write.csv(p2_fe, file.path(P2_OUT, "Table4_P2_INLA_Dropout_FixedEffects.csv"), row.names = FALSE)
write.csv(p2_dg, file.path(P2_OUT, "Table5_P2_INLA_Dropout_Diagnostics.csv"), row.names = FALSE)
print(p2_dg)

# ==============================================================================
# PART 3: PAPER 3 — 229-District Nationwide Learning Equity (Upgraded with NTS Wage, 2025 Census BA+, Daytime Pop, Hagwon, PAPS 21.4M!)
# ==============================================================================
cat("\n=== [PAPER 3] R-INLA 223-District Nationwide Learning Equity Suite ===\n")

# 3A: Public Library Loans (2024, NB + BYM2, with NTS Wage + Census BA+ + Daytime Pop + Negative Control!)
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
    z_wage = safe_z(ifelse(is.na(wage_res_avg_mkrw), median(wage_res_avg_mkrw, na.rm=TRUE), wage_res_avg_mkrw)),
    z_ba25 = safe_z(ifelse(is.na(adult_ba_plus_pct_2025), median(adult_ba_plus_pct_2025, na.rm=TRUE), adult_ba_plus_pct_2025)),
    z_day = safe_z(ifelse(is.na(daytime_pop_index_2025), median(daytime_pop_index_2025, na.rm=TRUE), daytime_pop_index_2025)),
    z_budget = safe_z(log1p(pmax(ifelse(is.na(public_lib_budget_krw1k_2024), 0, public_lib_budget_krw1k_2024), 0))),
    z_staff = safe_z(100000 * ifelse(is.na(public_lib_librarians_2024), 0, public_lib_librarians_2024) / pmax(pop_total, 1)),
    z_hagwon = safe_z(ifelse(is.na(hagwon_per_1k), median(hagwon_per_1k, na.rm=TRUE), hagwon_per_1k)),
    z_road_nc = safe_z(ifelse(is.na(road_paving_pct), median(road_paving_pct, na.rm=TRUE), road_paving_pct))
  )

# Model 3A: Public Library Loans (NB + BYM2, Queen & KNN4 & Negative Control)
d3a <- d3_24 %>% filter(!is.na(public_lib_loans_2024), !is.na(expected_lib_loans_2024), expected_lib_loans_2024 > 0)
f_3a <- public_lib_loans_2024 ~ rural + z_sex + z_older + z_fiscal + z_wage + z_ba25 + z_budget + z_staff +
  f(region_id, model = "bym2", graph = g_queen, scale.model = TRUE, hyper = pc_bym2)
m3a <- inla(f_3a, family = "nbinomial", E = expected_lib_loans_2024, data = d3a, control.compute = list(dic=TRUE, waic=TRUE, cpo=TRUE), safe = TRUE)
m3a_nc <- inla(update(f_3a, . ~ . + z_road_nc), family = "nbinomial", E = expected_lib_loans_2024, data = d3a, control.compute = list(dic=TRUE, waic=TRUE, cpo=TRUE), safe = TRUE)

# Model 3B: College Advancement Rate (2025, Beta-Binomial + BYM2, with NTS Wage + Census BA+ + Hagwon!)
d3b <- d3_24 %>% filter(!is.na(college_entrants_2025), !is.na(hs_graduates_2025), hs_graduates_2025 > 0)
f_3b <- college_entrants_2025 ~ rural + z_sex + z_older + z_fiscal + z_wage + z_ba25 + z_hagwon +
  f(region_id, model = "bym2", graph = g_queen, scale.model = TRUE, hyper = pc_bym2)
m3b <- inla(f_3b, family = "betabinomial", Ntrials = hs_graduates_2025, data = d3b, control.compute = list(dic=TRUE, waic=TRUE, cpo=TRUE), safe = TRUE)
m3b_nc <- inla(update(f_3b, . ~ . + z_road_nc), family = "betabinomial", Ntrials = hs_graduates_2025, data = d3b, control.compute = list(dic=TRUE, waic=TRUE, cpo=TRUE), safe = TRUE)

# Model 3C: Adolescent PAPS Low-Fitness (Grades 4-5, 21.4M students, 2019-2025, Beta-Binomial + BYM2 + RW1 + IID!)
d3c <- sup %>%
  filter(year >= 2019 & year <= 2025, !is.na(paps_lowfit_n), !is.na(paps_total_n), paps_total_n > 0) %>%
  mutate(
    low_int = as.integer(round(paps_lowfit_n)),
    tot_int = as.integer(round(paps_total_n)),
    year_id = as.integer(year - 2018),
    year_iid = year_id,
    rural = ifelse(ur2 == "Rural", 1, 0),
    metro_gu = ifelse(ur3 == "Metro_Gu", 1, 0),
    z_fiscal = safe_z(ifelse(is.na(fiscal_autonomy), median(fiscal_autonomy, na.rm=TRUE), fiscal_autonomy)),
    z_wage = safe_z(ifelse(is.na(wage_res_avg_mkrw), median(wage_res_avg_mkrw, na.rm=TRUE), wage_res_avg_mkrw)),
    z_ba25 = safe_z(ifelse(is.na(adult_ba_plus_pct_2025), median(adult_ba_plus_pct_2025, na.rm=TRUE), adult_ba_plus_pct_2025)),
    z_hagwon = safe_z(ifelse(is.na(hagwon_per_1k), median(hagwon_per_1k, na.rm=TRUE), hagwon_per_1k)),
    z_green = safe_z(ifelse(is.na(green_area_pct), median(green_area_pct, na.rm=TRUE), green_area_pct)),
    z_road_nc = safe_z(ifelse(is.na(road_paving_pct), median(road_paving_pct, na.rm=TRUE), road_paving_pct))
  )
cat("Model 3C PAPS rows:", nrow(d3c), "districts:", length(unique(d3c$region_id)), "\n")
f_3c <- low_int ~ metro_gu + rural + z_fiscal + z_wage + z_ba25 + z_hagwon + z_green +
  f(region_id, model = "bym2", graph = g_queen, scale.model = TRUE, hyper = pc_bym2) +
  f(year_id, model = "rw1", scale.model = TRUE, hyper = pc_prec) +
  f(year_iid, model = "iid", hyper = pc_prec)
m3c <- inla(f_3c, family = "betabinomial", Ntrials = tot_int, data = d3c, control.compute = list(dic=TRUE, waic=TRUE, cpo=TRUE), safe = TRUE)

# Model 3D: After-School Participation Mirror Image (2019-2025, Beta logit + BYM2 + RW1 + IID!)
d3d <- sup %>%
  filter(year >= 2019 & year <= 2025, !is.na(afterschool_part_pct)) %>%
  mutate(
    y_as = pmin(pmax(afterschool_part_pct / 100, 0.005), 0.995),
    year_id = as.integer(year - 2018),
    year_iid = year_id,
    rural = ifelse(ur2 == "Rural", 1, 0),
    z_fiscal = safe_z(ifelse(is.na(fiscal_autonomy), median(fiscal_autonomy, na.rm=TRUE), fiscal_autonomy)),
    z_wage = safe_z(ifelse(is.na(wage_res_avg_mkrw), median(wage_res_avg_mkrw, na.rm=TRUE), wage_res_avg_mkrw)),
    z_ba25 = safe_z(ifelse(is.na(adult_ba_plus_pct_2025), median(adult_ba_plus_pct_2025, na.rm=TRUE), adult_ba_plus_pct_2025)),
    z_hagwon = safe_z(ifelse(is.na(hagwon_per_1k), median(hagwon_per_1k, na.rm=TRUE), hagwon_per_1k)),
    z_emp = safe_z(ifelse(is.na(emp_rate), median(emp_rate, na.rm=TRUE), emp_rate))
  )
f_3d <- y_as ~ rural + z_fiscal + z_wage + z_ba25 + z_hagwon + z_emp +
  f(region_id, model = "bym2", graph = g_queen, scale.model = TRUE, hyper = pc_bym2) +
  f(year_id, model = "rw1", scale.model = TRUE, hyper = pc_prec) +
  f(year_iid, model = "iid", hyper = pc_prec)
m3d <- inla(f_3d, family = "beta", data = d3d, control.compute = list(dic=TRUE, waic=TRUE, cpo=TRUE), safe = TRUE)

# Save Paper 3 Fixed Effects, Diagnostics & RW1 Temporal Curves (PAPS & After-School!)
p3_fe <- bind_rows(
  extract_fe(m3a,    "M3A_PublicLibraryLoans_NB_BYM2", "IRR"),
  extract_fe(m3a_nc, "M3A_NegControl_Road", "IRR"),
  extract_fe(m3b,    "M3B_CollegeAdvancement_BB_BYM2", "OR"),
  extract_fe(m3b_nc, "M3B_NegControl_Road", "OR"),
  extract_fe(m3c,    "M3C_PAPS_LowFitness_21M_BB_BYM2_RW1", "OR"),
  extract_fe(m3d,    "M3D_AfterSchool_Mirror_Beta_BYM2_RW1", "OR")
)
p3_dg <- bind_rows(
  extract_diag(m3a,    "M3A_PublicLibraryLoans_NB_BYM2", "nbinomial", nrow(d3a)),
  extract_diag(m3a_nc, "M3A_NegControl_Road", "nbinomial", nrow(d3a)),
  extract_diag(m3b,    "M3B_CollegeAdvancement_BB_BYM2", "betabinomial", nrow(d3b)),
  extract_diag(m3b_nc, "M3B_NegControl_Road", "betabinomial", nrow(d3b)),
  extract_diag(m3c,    "M3C_PAPS_LowFitness_21M_BB_BYM2_RW1", "betabinomial", nrow(d3c)),
  extract_diag(m3d,    "M3D_AfterSchool_Mirror_Beta_BYM2_RW1", "beta", nrow(d3d))
)
rw_p3 <- bind_rows(
  data.frame(year = 2019:2025, model = "PAPS_LowFitness_OR",
             median = round(exp(m3c$summary.random$year_id$`0.5quant`), 3),
             low = round(exp(m3c$summary.random$year_id$`0.025quant`), 3),
             high = round(exp(m3c$summary.random$year_id$`0.975quant`), 3)),
  data.frame(year = 2019:2025, model = "AfterSchool_Part_OR",
             median = round(exp(m3d$summary.random$year_id$`0.5quant`), 3),
             low = round(exp(m3d$summary.random$year_id$`0.025quant`), 3),
             high = round(exp(m3d$summary.random$year_id$`0.975quant`), 3))
)
write.csv(p3_fe, file.path(P3_OUT, "Table1_P3_INLA_BYM2_All4Outcomes_FixedEffects.csv"), row.names = FALSE)
write.csv(p3_dg, file.path(P3_OUT, "Table2_P3_INLA_BYM2_Diagnostics.csv"), row.names = FALSE)
write.csv(rw_p3, file.path(P3_OUT, "Table3_P3_INLA_RW1_Temporal_PAPS_and_AfterSchool.csv"), row.names = FALSE)

cat("\n=== PAPER 3 DIAGNOSTICS ===\n")
print(p3_dg)
cat("\n=== PAPER 3 CREDIBLE FIXED EFFECTS (excludes 1.0) ===\n")
print(p3_fe %>% filter(term != "(Intercept)", credible == "YES"))
cat("\n=== PAPER 3 RW1 TEMPORAL CURVES (2019-2025) ===\n")
print(rw_p3)
cat("\n=== ALL P1, P2, P3 R-INLA PLAYBOOK MODELS COMPLETE ===\n")
