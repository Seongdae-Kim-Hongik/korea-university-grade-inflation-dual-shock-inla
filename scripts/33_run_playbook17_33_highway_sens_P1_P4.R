suppressPackageStartupMessages({
  library(MASS)
  library(INLA)
  library(sf)
  library(spdep)
  library(dplyr)
})
select <- dplyr::select

# STRICT CPU CONTROL (Playbook 33 §0.6)
inla.setOption(num.threads = "1:1")
set.seed(20261213)
cat("VERIFIED INLA num.threads =", inla.getOption("num.threads"), "\n")

BASE   <- Sys.getenv("SNU_CTL_BASE", ".")
PROC   <- file.path(BASE, "02_Processed_Datasets")
P1_OUT <- file.path(BASE, "05_Paper1_GradeInflation_ITS_INLA", "01_결과표")
P2_OUT <- file.path(BASE, "06_Paper2_Attrition_UrbanRural_INLA", "01_결과표")
P3_OUT <- file.path(BASE, "07_Paper3_229District_LearningEquity_BYM2", "01_결과표")
P4_OUT <- file.path(BASE, "08_Paper4_ShadowEducation_NEIS_138k_Weekly_BYM2", "01_결과표")
G_PATH <- file.path(P3_OUT, "korea_queen_223.graph")
GPKG   <- Sys.getenv("KOREA_SIGUNGU_GPKG", "data/sigungu_229.gpkg")

shp <- st_read(GPKG, quiet = TRUE)
shp$sig_cd <- as.character(shp$sigungu_cd)
shp$area_km2 <- as.numeric(st_area(shp)) / 1e6
nb_all <- poly2nb(shp, queen = TRUE)
shp_conn <- shp[card(nb_all) > 0, ]
id_map <- data.frame(sig_cd = shp_conn$sig_cd, region_id = seq_len(nrow(shp_conn)),
                     area_km2 = shp_conn$area_km2, stringsAsFactors = FALSE)
g_queen <- inla.read.graph(G_PATH)

pc_bym2 <- list(prec = list(prior = "pc.prec", param = c(0.5, 0.01)),
                phi  = list(prior = "pc",      param = c(0.5, 2/3)))
pc_prec <- list(prec = list(prior = "pc.prec", param = c(0.5, 0.01)))
cc <- list(dic = TRUE, waic = TRUE, cpo = TRUE)
ci <- list(int.strategy = "eb")

safe_z <- function(x) {
  x2 <- ifelse(is.na(x), median(x, na.rm = TRUE), x)
  s <- sd(x2, na.rm = TRUE)
  if (is.na(s) || s == 0) return(rep(0, length(x2)))
  (x2 - mean(x2, na.rm = TRUE)) / s
}

fmt_est <- function(val, lo, hi) {
  near1 <- (abs(round(lo, 3) - 1) < 1e-9) || (abs(round(hi, 3) - 1) < 1e-9)
  d <- if (near1) 4 else 3
  sprintf(paste0("%.", d, "f (%.", d, "f-%.", d, "f)"), val, lo, hi)
}

# VanderWeele & Ding (2017) E-value for Ratio (RR/IRR/OR)
calc_evalue <- function(est, lo, hi) {
  rr_pt <- ifelse(est >= 1, est, 1 / est)
  e_pt  <- rr_pt + sqrt(pmax(rr_pt * (rr_pt - 1), 0))
  # Bound closest to 1
  if (lo <= 1 && hi >= 1) {
    e_ci <- 1.0
  } else if (est >= 1) {
    e_ci <- lo + sqrt(pmax(lo * (lo - 1), 0))
  } else {
    rr_b <- 1 / hi
    e_ci <- rr_b + sqrt(pmax(rr_b * (rr_b - 1), 0))
  }
  c(e_point = round(e_pt, 2), e_ci = round(e_ci, 2))
}

pull_term <- function(fit, spec, term) {
  fe <- fit$summary.fixed
  if (!(term %in% rownames(fe))) return(NULL)
  r <- fe[term, ]
  est <- exp(r$mean); lo <- exp(r$`0.025quant`); hi <- exp(r$`0.975quant`)
  ev <- calc_evalue(est, lo, hi)
  data.frame(
    spec = spec, term = term,
    est = round(est, 4), cri_low = round(lo, 4), cri_high = round(hi, 4),
    est_fmt = fmt_est(est, lo, hi),
    credible = ifelse(r$`0.025quant` > 0 | r$`0.975quant` < 0, "YES", "no"),
    waic = round(fit$waic$waic, 1),
    e_value_pt = ev["e_point"], e_value_ci = ev["e_ci"],
    stringsAsFactors = FALSE
  )
}

sup <- read.csv(file.path(PROC, "13_SUPER_MASTER_전국229시군구_교육학습사회경제_2011_2025.csv"), stringsAsFactors = FALSE)
sup$sig_cd <- as.character(sup$sig_cd)
sup <- sup %>% inner_join(id_map, by = "sig_cd") %>%
  mutate(pop_dens_km2 = pop_total / pmax(area_km2, 0.1))

age_df <- read.csv(file.path(PROC, "18_KOSIS_229시군구_성연령5세별_학령인구_2005_2025.csv"), stringsAsFactors = FALSE)
age_df$sig_cd <- as.character(age_df$sig_cd)

# ==============================================================================
# P1: Pop-Density, Parsimonious, LOYO (2016-2025), E-values
# ==============================================================================
cat("=== [P1 Highway Sens: PopDens, Parsimonious, LOYO, E-value] ===\n"); flush.console()
d1 <- sup %>%
  filter(year >= 2016 & year <= 2025, !is.na(hei_gened_a_pct), !is.na(per_student_exp_mkrw),
         !is.na(fulltime_teaching_pct), !is.na(small_le20_pct), !is.na(youth_pop_pct),
         !is.na(fiscal_autonomy), !is.na(road_paving_pct)) %>%
  mutate(
    y_prop = pmin(pmax(hei_gened_a_pct / 100, 0.005), 0.995),
    year_id = as.integer(year - 2015), year_iid = year_id,
    rural = ifelse(ur2 == "Rural", 1, 0),
    z_ft = safe_z(fulltime_teaching_pct), z_small = safe_z(small_le20_pct),
    z_exp = safe_z(log1p(pmax(per_student_exp_mkrw, 0))), z_youth = safe_z(youth_pop_pct),
    z_fiscal = safe_z(fiscal_autonomy), z_ba25 = safe_z(adult_ba_plus_pct_2025),
    z_popdens = safe_z(log1p(pmax(pop_dens_km2, 0)))
  )
f1_full <- y_prop ~ capital_area + rural + z_ft + z_small + z_exp + z_youth + z_fiscal + z_ba25 +
  f(region_id, model = "bym2", graph = g_queen, scale.model = TRUE, hyper = pc_bym2) +
  f(year_id, model = "rw1", scale.model = TRUE, hyper = pc_prec) + f(year_iid, model = "iid", hyper = pc_prec)
f1_pd   <- update(f1_full, . ~ . + z_popdens)
f1_pars <- y_prop ~ capital_area + rural + z_exp +
  f(region_id, model = "bym2", graph = g_queen, scale.model = TRUE, hyper = pc_bym2) +
  f(year_id, model = "rw1", scale.model = TRUE, hyper = pc_prec) + f(year_iid, model = "iid", hyper = pc_prec)

m1_full <- inla(f1_full, family = "beta", data = d1, control.compute = cc, control.inla = ci, safe = TRUE)
m1_pd   <- inla(f1_pd,   family = "beta", data = d1, control.compute = cc, control.inla = ci, safe = TRUE)
m1_pars <- inla(f1_pars, family = "beta", data = d1, control.compute = cc, control.inla = ci, safe = TRUE)

p1_rows <- list(
  pull_term(m1_full, "P1_Full_Principal", "z_exp"),
  pull_term(m1_full, "P1_Full_Principal", "rural"),
  pull_term(m1_pd,   "P1_Plus_PopDensity", "z_exp"),
  pull_term(m1_pd,   "P1_Plus_PopDensity", "rural"),
  pull_term(m1_pd,   "P1_Plus_PopDensity", "z_popdens"),
  pull_term(m1_pars, "P1_Parsimonious", "z_exp"),
  pull_term(m1_pars, "P1_Parsimonious", "rural")
)
for (yr in 2016:2025) {
  d1_l <- d1 %>% filter(year != yr) %>% mutate(year_id = as.integer(factor(year)), year_iid = year_id)
  m_l <- inla(f1_full, family = "beta", data = d1_l, control.compute = cc, control.inla = ci, safe = TRUE)
  p1_rows[[length(p1_rows)+1]] <- pull_term(m_l, paste0("P1_LOYO_drop_", yr), "z_exp")
  p1_rows[[length(p1_rows)+1]] <- pull_term(m_l, paste0("P1_LOYO_drop_", yr), "rural")
}
p1_hw <- bind_rows(p1_rows)
write.csv(p1_hw, file.path(P1_OUT, "TableS6_P1_HighwaySens_PopDens_Parsimonious_LOYO_Evalue.csv"), row.names = FALSE)
cat("P1 LOYO z_exp credible:", sum(p1_hw$credible[grepl("LOYO", p1_hw$spec) & p1_hw$term=="z_exp"]=="YES"), "/ 10 | rural:",
    sum(p1_hw$credible[grepl("LOYO", p1_hw$spec) & p1_hw$term=="rural"]=="YES"), "/ 10\n"); flush.console()

# ==============================================================================
# P2: Pop-Density, Parsimonious, LOYO (2016-2025), E-values
# ==============================================================================
cat("=== [P2 Highway Sens: PopDens, Parsimonious, LOYO, E-value] ===\n"); flush.console()
d2 <- sup %>%
  filter(year >= 2016 & year <= 2025, !is.na(dropout_n), !is.na(enrolled_n), enrolled_n > 0,
         !is.na(per_student_exp_mkrw), !is.na(fulltime_teaching_pct), !is.na(small_le20_pct),
         !is.na(student_faculty_ratio), !is.na(fiscal_autonomy), !is.na(road_paving_pct)) %>%
  mutate(
    dropout_int = as.integer(round(dropout_n)), enrolled_int = as.integer(round(enrolled_n)),
    year_id = as.integer(year - 2015), year_iid = year_id,
    rural = ifelse(ur2 == "Rural", 1, 0),
    z_ft = safe_z(fulltime_teaching_pct), z_small = safe_z(small_le20_pct),
    z_exp = safe_z(log1p(pmax(per_student_exp_mkrw, 0))), z_sfr = safe_z(student_faculty_ratio),
    z_fiscal = safe_z(fiscal_autonomy), z_ynm = safe_z(ifelse(is.na(youth_netmig_rate), 0, youth_netmig_rate)),
    z_popdens = safe_z(log1p(pmax(pop_dens_km2, 0)))
  )
f2_full <- dropout_int ~ capital_area + rural + z_ft + z_small + z_exp + z_sfr + z_fiscal + z_ynm +
  f(region_id, model = "bym2", graph = g_queen, scale.model = TRUE, hyper = pc_bym2) +
  f(year_id, model = "rw1", scale.model = TRUE, hyper = pc_prec) + f(year_iid, model = "iid", hyper = pc_prec)
f2_pd   <- update(f2_full, . ~ . + z_popdens)
f2_pars <- dropout_int ~ capital_area + rural + z_exp + z_sfr +
  f(region_id, model = "bym2", graph = g_queen, scale.model = TRUE, hyper = pc_bym2) +
  f(year_id, model = "rw1", scale.model = TRUE, hyper = pc_prec) + f(year_iid, model = "iid", hyper = pc_prec)

m2_full <- inla(f2_full, family = "betabinomial", Ntrials = enrolled_int, data = d2, control.compute = cc, control.inla = ci, safe = TRUE)
m2_pd   <- inla(f2_pd,   family = "betabinomial", Ntrials = enrolled_int, data = d2, control.compute = cc, control.inla = ci, safe = TRUE)
m2_pars <- inla(f2_pars, family = "betabinomial", Ntrials = enrolled_int, data = d2, control.compute = cc, control.inla = ci, safe = TRUE)

p2_rows <- list(
  pull_term(m2_full, "P2_Full_Principal", "z_exp"),
  pull_term(m2_full, "P2_Full_Principal", "z_sfr"),
  pull_term(m2_pd,   "P2_Plus_PopDensity", "z_exp"),
  pull_term(m2_pd,   "P2_Plus_PopDensity", "z_sfr"),
  pull_term(m2_pd,   "P2_Plus_PopDensity", "z_popdens"),
  pull_term(m2_pars, "P2_Parsimonious", "z_exp"),
  pull_term(m2_pars, "P2_Parsimonious", "z_sfr")
)
for (yr in 2016:2025) {
  d2_l <- d2 %>% filter(year != yr) %>% mutate(year_id = as.integer(factor(year)), year_iid = year_id)
  m_l <- inla(f2_full, family = "betabinomial", Ntrials = enrolled_int, data = d2_l, control.compute = cc, control.inla = ci, safe = TRUE)
  p2_rows[[length(p2_rows)+1]] <- pull_term(m_l, paste0("P2_LOYO_drop_", yr), "z_exp")
  p2_rows[[length(p2_rows)+1]] <- pull_term(m_l, paste0("P2_LOYO_drop_", yr), "z_sfr")
}
p2_hw <- bind_rows(p2_rows)
write.csv(p2_hw, file.path(P2_OUT, "TableS6_P2_HighwaySens_PopDens_Parsimonious_LOYO_Evalue.csv"), row.names = FALSE)
cat("P2 LOYO z_exp credible:", sum(p2_hw$credible[grepl("LOYO", p2_hw$spec) & p2_hw$term=="z_exp"]=="YES"), "/ 10 | z_sfr:",
    sum(p2_hw$credible[grepl("LOYO", p2_hw$spec) & p2_hw$term=="z_sfr"]=="YES"), "/ 10\n"); flush.console()

# ==============================================================================
# P3: Pop-Density, Parsimonious, LOYO (PAPS 2019-2025), E-values
# ==============================================================================
cat("=== [P3 Highway Sens: PopDens, Parsimonious, LOYO, E-value] ===\n"); flush.console()
d3c <- sup %>%
  filter(year >= 2019 & year <= 2025, !is.na(paps_lowfit_n), !is.na(paps_total_n), paps_total_n > 0) %>%
  mutate(
    low_int = as.integer(round(paps_lowfit_n)), tot_int = as.integer(round(paps_total_n)),
    year_id = as.integer(year - 2018), year_iid = year_id,
    rural = ifelse(ur2 == "Rural", 1, 0), metro_gu = ifelse(ur3 == "Metro_Gu", 1, 0),
    z_fiscal = safe_z(fiscal_autonomy), z_wage = safe_z(wage_res_avg_mkrw),
    z_ba25 = safe_z(adult_ba_plus_pct_2025), z_hagwon = safe_z(hagwon_per_1k),
    z_green = safe_z(green_area_pct), z_popdens = safe_z(log1p(pmax(pop_dens_km2, 0)))
  )
f3c_full <- low_int ~ metro_gu + rural + z_fiscal + z_wage + z_ba25 + z_hagwon + z_green +
  f(region_id, model = "bym2", graph = g_queen, scale.model = TRUE, hyper = pc_bym2) +
  f(year_id, model = "rw1", scale.model = TRUE, hyper = pc_prec) + f(year_iid, model = "iid", hyper = pc_prec)
f3c_pd   <- update(f3c_full, . ~ . + z_popdens)
f3c_pars <- low_int ~ metro_gu + rural + z_ba25 +
  f(region_id, model = "bym2", graph = g_queen, scale.model = TRUE, hyper = pc_bym2) +
  f(year_id, model = "rw1", scale.model = TRUE, hyper = pc_prec) + f(year_iid, model = "iid", hyper = pc_prec)

m3c_full <- inla(f3c_full, family = "betabinomial", Ntrials = tot_int, data = d3c, control.compute = cc, control.inla = ci, safe = TRUE)
m3c_pd   <- inla(f3c_pd,   family = "betabinomial", Ntrials = tot_int, data = d3c, control.compute = cc, control.inla = ci, safe = TRUE)
m3c_pars <- inla(f3c_pars, family = "betabinomial", Ntrials = tot_int, data = d3c, control.compute = cc, control.inla = ci, safe = TRUE)

p3_rows <- list(
  pull_term(m3c_full, "M3C_PAPS_Full", "metro_gu"),
  pull_term(m3c_full, "M3C_PAPS_Full", "rural"),
  pull_term(m3c_full, "M3C_PAPS_Full", "z_ba25"),
  pull_term(m3c_pd,   "M3C_PAPS_Plus_PopDensity", "metro_gu"),
  pull_term(m3c_pd,   "M3C_PAPS_Plus_PopDensity", "rural"),
  pull_term(m3c_pd,   "M3C_PAPS_Plus_PopDensity", "z_ba25"),
  pull_term(m3c_pd,   "M3C_PAPS_Plus_PopDensity", "z_popdens"),
  pull_term(m3c_pars, "M3C_PAPS_Parsimonious", "metro_gu"),
  pull_term(m3c_pars, "M3C_PAPS_Parsimonious", "rural"),
  pull_term(m3c_pars, "M3C_PAPS_Parsimonious", "z_ba25")
)
for (yr in 2019:2025) {
  d3_l <- d3c %>% filter(year != yr) %>% mutate(year_id = as.integer(factor(year)), year_iid = year_id)
  m_l <- inla(f3c_full, family = "betabinomial", Ntrials = tot_int, data = d3_l, control.compute = cc, control.inla = ci, safe = TRUE)
  p3_rows[[length(p3_rows)+1]] <- pull_term(m_l, paste0("M3C_LOYO_drop_", yr), "metro_gu")
  p3_rows[[length(p3_rows)+1]] <- pull_term(m_l, paste0("M3C_LOYO_drop_", yr), "rural")
  p3_rows[[length(p3_rows)+1]] <- pull_term(m_l, paste0("M3C_LOYO_drop_", yr), "z_ba25")
}
p3_hw <- bind_rows(p3_rows)
write.csv(p3_hw, file.path(P3_OUT, "TableS8_P3_HighwaySens_PopDens_Parsimonious_LOYO_Evalue.csv"), row.names = FALSE)
cat("P3 LOYO rural credible:", sum(p3_hw$credible[grepl("LOYO", p3_hw$spec) & p3_hw$term=="rural"]=="YES"), "/ 7 | z_ba25:",
    sum(p3_hw$credible[grepl("LOYO", p3_hw$spec) & p3_hw$term=="z_ba25"]=="YES"), "/ 7\n"); flush.console()

# ==============================================================================
# P4: Pop-Density, Parsimonious, LOYO (2012-2025 School-Age M4C + M4B), E-values
# ==============================================================================
cat("=== [P4 Highway Sens: PopDens, Parsimonious, LOYO, E-value] ===\n"); flush.console()
d4 <- read.csv(file.path(P4_OUT, "P4_229District_Clean_Master.csv"), stringsAsFactors = FALSE)
d4$sig_cd <- as.character(d4$sig_cd)
age_2024 <- age_df %>% filter(year == 2024) %>% select(sig_cd, pop_schoolage_05_19_all)
d4b <- d4 %>% inner_join(id_map, by = "sig_cd") %>% left_join(age_2024, by = "sig_cd") %>%
  filter(!is.na(pop_total), pop_total > 0, !is.na(pop_schoolage_05_19_all), pop_schoolage_05_19_all > 0) %>%
  mutate(
    rural = ifelse(ur2 == "Rural", 1, 0),
    z_older = safe_z(elderly_65_pct), z_fiscal = safe_z(fiscal_autonomy),
    z_wage = safe_z(wage_res_avg_mkrw), z_ba25 = safe_z(adult_ba_plus_pct_2025),
    z_after = safe_z(afterschool_part_pct), z_lib = safe_z(lib_loans_pc),
    z_popdens = safe_z(log1p(pmax(pop_total / pmax(area_km2, 0.1), 0))),
    cap_int = as.integer(round(ifelse(is.na(neis_cap_sum), 0, neis_cap_sum)))
  )
d4b$E_cap_sa <- d4b$pop_schoolage_05_19_all * (sum(d4b$cap_int) / sum(d4b$pop_schoolage_05_19_all))

f4b_full <- cap_int ~ rural + capital_area + z_older + z_fiscal + z_wage + z_ba25 + z_after + z_lib +
  f(region_id, model = "bym2", graph = g_queen, scale.model = TRUE, hyper = pc_bym2)
f4b_pd   <- update(f4b_full, . ~ . + z_popdens)
f4b_pars <- cap_int ~ rural + capital_area + z_ba25 + z_after +
  f(region_id, model = "bym2", graph = g_queen, scale.model = TRUE, hyper = pc_bym2)
m4b_full <- inla(f4b_full, family = "nbinomial", E = E_cap_sa, data = d4b, control.compute = cc, control.inla = ci, safe = TRUE)
m4b_pd   <- inla(f4b_pd,   family = "nbinomial", E = E_cap_sa, data = d4b, control.compute = cc, control.inla = ci, safe = TRUE)
m4b_pars <- inla(f4b_pars, family = "nbinomial", E = E_cap_sa, data = d4b, control.compute = cc, control.inla = ci, safe = TRUE)

dy <- read.csv(file.path(P4_OUT, "P4_229District_Year_Openings_2012_2025.csv"), stringsAsFactors = FALSE)
dy$sig_cd <- as.character(dy$sig_cd)
dy <- dy %>% inner_join(id_map, by = "sig_cd") %>%
  left_join(age_df %>% select(sig_cd, year, pop_schoolage_05_19_all), by = c("sig_cd", "year")) %>%
  filter(!is.na(pop_total), pop_total > 0, !is.na(pop_schoolage_05_19_all), pop_schoolage_05_19_all > 0) %>%
  mutate(
    year_id = as.integer(year - 2011), year_iid = year_id,
    rural = ifelse(ur2 == "Rural", 1, 0),
    z_older = safe_z(elderly_65_pct), z_fiscal = safe_z(fiscal_autonomy),
    z_wage = safe_z(wage_res_avg_mkrw), z_ba25 = safe_z(adult_ba_plus_pct_2025),
    z_popdens = safe_z(log1p(pmax(pop_total / pmax(area_km2, 0.1), 0)))
  )
dy$E_open_sa <- dy$pop_schoolage_05_19_all * (sum(dy$new_open_total) / sum(dy$pop_schoolage_05_19_all))

f4c_full <- new_open_total ~ rural + capital_area + z_older + z_fiscal + z_wage + z_ba25 +
  f(region_id, model = "bym2", graph = g_queen, scale.model = TRUE, hyper = pc_bym2) +
  f(year_id, model = "rw1", scale.model = TRUE, hyper = pc_prec) + f(year_iid, model = "iid", hyper = pc_prec)
f4c_pd   <- update(f4c_full, . ~ . + z_popdens)
f4c_pars <- new_open_total ~ rural + capital_area + z_older + z_ba25 +
  f(region_id, model = "bym2", graph = g_queen, scale.model = TRUE, hyper = pc_bym2) +
  f(year_id, model = "rw1", scale.model = TRUE, hyper = pc_prec) + f(year_iid, model = "iid", hyper = pc_prec)

m4c_full <- inla(f4c_full, family = "nbinomial", E = E_open_sa, data = dy, control.compute = cc, control.inla = ci, safe = TRUE)
m4c_pd   <- inla(f4c_pd,   family = "nbinomial", E = E_open_sa, data = dy, control.compute = cc, control.inla = ci, safe = TRUE)
m4c_pars <- inla(f4c_pars, family = "nbinomial", E = E_open_sa, data = dy, control.compute = cc, control.inla = ci, safe = TRUE)

p4_rows <- list(
  pull_term(m4b_full, "M4B_Cap_SA_Full", "z_ba25"),
  pull_term(m4b_full, "M4B_Cap_SA_Full", "z_after"),
  pull_term(m4b_pd,   "M4B_Cap_SA_Plus_PopDensity", "z_ba25"),
  pull_term(m4b_pd,   "M4B_Cap_SA_Plus_PopDensity", "z_after"),
  pull_term(m4b_pd,   "M4B_Cap_SA_Plus_PopDensity", "z_popdens"),
  pull_term(m4b_pars, "M4B_Cap_SA_Parsimonious", "z_ba25"),
  pull_term(m4b_pars, "M4B_Cap_SA_Parsimonious", "z_after"),
  pull_term(m4c_full, "M4C_Open_SA_Full", "z_ba25"),
  pull_term(m4c_full, "M4C_Open_SA_Full", "z_older"),
  pull_term(m4c_pd,   "M4C_Open_SA_Plus_PopDensity", "z_ba25"),
  pull_term(m4c_pd,   "M4C_Open_SA_Plus_PopDensity", "z_older"),
  pull_term(m4c_pd,   "M4C_Open_SA_Plus_PopDensity", "z_popdens"),
  pull_term(m4c_pars, "M4C_Open_SA_Parsimonious", "z_ba25"),
  pull_term(m4c_pars, "M4C_Open_SA_Parsimonious", "z_older")
)
for (yr in 2012:2025) {
  dy_l <- dy %>% filter(year != yr) %>% mutate(year_id = as.integer(factor(year)), year_iid = year_id)
  m_l <- inla(f4c_full, family = "nbinomial", E = E_open_sa, data = dy_l, control.compute = cc, control.inla = ci, safe = TRUE)
  p4_rows[[length(p4_rows)+1]] <- pull_term(m_l, paste0("M4C_LOYO_drop_", yr), "z_ba25")
  p4_rows[[length(p4_rows)+1]] <- pull_term(m_l, paste0("M4C_LOYO_drop_", yr), "z_older")
}
p4_hw <- bind_rows(p4_rows)
write.csv(p4_hw, file.path(P4_OUT, "TableS10_P4_HighwaySens_PopDens_Parsimonious_LOYO_Evalue.csv"), row.names = FALSE)
cat("P4 LOYO z_ba25 credible:", sum(p4_hw$credible[grepl("LOYO", p4_hw$spec) & p4_hw$term=="z_ba25"]=="YES"), "/ 14 | z_older:",
    sum(p4_hw$credible[grepl("LOYO", p4_hw$spec) & p4_hw$term=="z_older"]=="YES"), "/ 14\n")
cat("=== ALL 4 PAPERS PLAYBOOK 17/33 HIGHWAY SENSITIVITY COMPLETE ===\n")
