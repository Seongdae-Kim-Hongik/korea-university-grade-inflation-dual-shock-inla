import os
import pandas as pd
import numpy as np

BASE = os.environ.get("SNU_CTL_BASE", ".")
PROC = os.path.join(BASE, "02_Processed_Datasets")

sup = pd.read_csv(os.path.join(PROC, "13_SUPER_MASTER_전국229시군구_교육학습사회경제_2011_2025.csv"), dtype={"sig_cd": str})
d10 = pd.read_csv(os.path.join(PROC, "10_INLA_Ready_229시군구_학습인프라_도서관_진학률_2024_2025.csv"), dtype={"sigungu_cd": str})
d4  = pd.read_csv(os.path.join(BASE, "08_Paper4_ShadowEducation_NEIS_138k_Weekly_BYM2/01_결과표/P4_229District_Clean_Master.csv"), dtype={"sig_cd": str})
dy  = pd.read_csv(os.path.join(BASE, "08_Paper4_ShadowEducation_NEIS_138k_Weekly_BYM2/01_결과표/P4_229District_Year_Openings_2012_2025.csv"), dtype={"sig_cd": str})

def audit_cols(df, cols, label_map, handling_map):
    rows = []
    n = len(df)
    for c in cols:
        if c not in df.columns:
            continue
        s = df[c]
        n_miss = int(s.isna().sum())
        pct_miss = round(100.0 * n_miss / max(n, 1), 2)
        n_zero = int((s == 0).sum()) if pd.api.types.is_numeric_dtype(s) else 0
        med = round(float(s.median(skipna=True)), 3) if pd.api.types.is_numeric_dtype(s) else np.nan
        q25 = round(float(s.quantile(0.25)), 3) if pd.api.types.is_numeric_dtype(s) else np.nan
        q75 = round(float(s.quantile(0.75)), 3) if pd.api.types.is_numeric_dtype(s) else np.nan
        rows.append({
            "covariate": label_map.get(c, c),
            "column": c,
            "n_total": n,
            "n_missing": n_miss,
            "pct_missing": pct_miss,
            "n_zeros": n_zero,
            "median_iqr": f"{med:.2f} ({q25:.2f}-{q75:.2f})" if np.isfinite(med) else "NA",
            "temporal_structure_and_handling": handling_map.get(c, "Time-varying annual record")
        })
    return pd.DataFrame(rows)

# Paper 1 (2016-2025)
d1 = sup[(sup["year"] >= 2016) & (sup["year"] <= 2025) & sup["hei_gened_a_pct"].notna()]
p1_audit = audit_cols(
    d1,
    ["hei_gened_a_pct", "fulltime_teaching_pct", "small_le20_pct", "per_student_exp_mkrw",
     "youth_pop_pct", "fiscal_autonomy", "adult_ba_plus_pct_2025", "road_paving_pct"],
    {"hei_gened_a_pct": "GenEd A-grade share (%)", "fulltime_teaching_pct": "Full-time faculty teaching share (%)",
     "small_le20_pct": "Small-class (<=20 students) share (%)", "per_student_exp_mkrw": "Per-student edu expenditure (M KRW)",
     "youth_pop_pct": "Youth population share (%)", "fiscal_autonomy": "Local fiscal autonomy (%)",
     "adult_ba_plus_pct_2025": "Adult BA+ attainment (%, 2025 Census)", "road_paving_pct": "Road paving ratio (%, neg. control)"},
    {"adult_ba_plus_pct_2025": "Time-invariant 2025 Census benchmark; mean-imputed if missing",
     "road_paving_pct": "Annual MOIS/KOSIS series; complete-case in P1",
     "per_student_exp_mkrw": "Annual AcademyInfo series; log1p-transformed & z-scored"}
)
p1_audit.to_csv(os.path.join(BASE, "05_Paper1_GradeInflation_ITS_INLA/01_결과표/TableS4_P1_DataQuality_Missingness_Audit.csv"), index=False)

# Paper 2 (2016-2025)
d2 = sup[(sup["year"] >= 2016) & (sup["year"] <= 2025) & sup["dropout_n"].notna() & (sup["enrolled_n"] > 0)]
p2_audit = audit_cols(
    d2,
    ["dropout_n", "enrolled_n", "fulltime_teaching_pct", "small_le20_pct", "per_student_exp_mkrw",
     "student_faculty_ratio", "fiscal_autonomy", "youth_netmig_rate", "road_paving_pct"],
    {"dropout_n": "Annual student dropouts (count)", "enrolled_n": "Enrolled student denominator (count)",
     "fulltime_teaching_pct": "Full-time faculty teaching share (%)", "small_le20_pct": "Small-class (<=20) share (%)",
     "per_student_exp_mkrw": "Per-student edu expenditure (M KRW)", "student_faculty_ratio": "Student-to-faculty ratio",
     "fiscal_autonomy": "Local fiscal autonomy (%)", "youth_netmig_rate": "Youth net migration rate (%)",
     "road_paving_pct": "Road paving ratio (%, neg. control)"},
    {"youth_netmig_rate": "Annual KOSIS migration series; 0-imputed if missing",
     "per_student_exp_mkrw": "Annual AcademyInfo series; log1p-transformed & z-scored"}
)
p2_audit.to_csv(os.path.join(BASE, "06_Paper2_Attrition_UrbanRural_INLA/01_결과표/TableS4_P2_DataQuality_Missingness_Audit.csv"), index=False)

# Paper 3 (2019-2025 PAPS/AfterSchool & 2024 Cross-section)
d3 = sup[(sup["year"] >= 2019) & (sup["year"] <= 2025)]
p3_audit = audit_cols(
    d3,
    ["paps_lowfit_n", "paps_total_n", "afterschool_part_pct", "public_lib_loans_2024",
     "public_lib_budget_krw1k_2024", "public_lib_librarians_2024", "fiscal_autonomy",
     "wage_res_avg_mkrw", "adult_ba_plus_pct_2025", "hagwon_per_1k", "green_area_pct",
     "emp_rate", "road_paving_pct"],
    {"paps_lowfit_n": "PAPS Grades 4-5 count", "paps_total_n": "PAPS tested students denominator",
     "afterschool_part_pct": "After-school participation (%)", "public_lib_loans_2024": "Public library loans (2024)",
     "public_lib_budget_krw1k_2024": "Public library budget (2024; rescaled per-capita in sensitivity)",
     "public_lib_librarians_2024": "Librarians per 100k residents (2024)", "fiscal_autonomy": "Local fiscal autonomy (%)",
     "wage_res_avg_mkrw": "NTS mean wage by residence (M KRW)", "adult_ba_plus_pct_2025": "Adult BA+ attainment (%, 2025 Census)",
     "hagwon_per_1k": "Private academies per 1,000 residents", "green_area_pct": "Green/park area share (%)",
     "emp_rate": "Local employment rate (%)", "road_paving_pct": "Road paving ratio (%, neg. control)"},
    {"adult_ba_plus_pct_2025": "Time-invariant 2025 Census benchmark (deterministic; no imputation uncertainty)",
     "wage_res_avg_mkrw": "Annual NTS series (2019-2023; 2023 carried forward to 2024-2025)",
     "public_lib_loans_2024": "2024 national library census cross-section",
     "public_lib_budget_krw1k_2024": "2024 cross-section; tested both log-total and log-per-capita",
     "hagwon_per_1k": "Time-varying/latest KOSIS-NEIS intensity; median-imputed if missing",
     "green_area_pct": "Annual cadastral series; carry-forward/median for missing years",
     "road_paving_pct": "Annual MOIS series; median-imputed if missing"}
)
p3_audit.to_csv(os.path.join(BASE, "07_Paper3_229District_LearningEquity_BYM2/01_결과표/TableS7_P3_DataQuality_Missingness_Audit.csv"), index=False)

# Paper 4 (229-district master + 2012-2025 openings)
p4_audit = audit_cols(
    dy,
    ["new_open_total", "pop_total", "elderly_65_pct", "fiscal_autonomy",
     "wage_res_avg_mkrw", "adult_ba_plus_pct_2025", "road_paving_pct"],
    {"new_open_total": "Annual new academy openings (NEIS count)", "pop_total": "Mid-year resident population (replaced by KOSIS ages 5-19 in primary)",
     "elderly_65_pct": "Older-adult (65+) share (%)", "fiscal_autonomy": "Local fiscal autonomy (%)",
     "wage_res_avg_mkrw": "NTS mean wage by residence (M KRW)", "adult_ba_plus_pct_2025": "Adult BA+ attainment (%, 2025 Census)",
     "road_paving_pct": "Road paving ratio (%, neg. control)"},
    {"adult_ba_plus_pct_2025": "Time-invariant 2025 Census benchmark (deterministic; no imputation uncertainty)",
     "wage_res_avg_mkrw": "NTS residence wage (latest carried forward across missing early/late years)",
     "new_open_total": "100.00% (138,451/138,451) NEIS administrative registry mapped to 229 districts; 0 missing"}
)
p4_audit.to_csv(os.path.join(BASE, "08_Paper4_ShadowEducation_NEIS_138k_Weekly_BYM2/01_결과표/TableS9_P4_DataQuality_Missingness_Audit.csv"), index=False)

print("DATA QUALITY AUDITS SAVED FOR ALL 4 PAPERS!")
for nm, df in [("P1", p1_audit), ("P2", p2_audit), ("P3", p3_audit), ("P4", p4_audit)]:
    print(f"  {nm}: {len(df)} vars, max missing = {df['pct_missing'].max()}%")
