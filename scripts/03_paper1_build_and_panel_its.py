import os, glob, re, json, warnings
import numpy as np
import pandas as pd
import statsmodels.api as sm
import statsmodels.formula.api as smf
from statsmodels.stats.outliers_influence import variance_inflation_factor

warnings.filterwarnings("ignore")

BASE = os.environ.get("SNU_CTL_BASE", ".")
RAW_AC = os.path.join(BASE, "01_Raw_Data", "academyinfo_bulk")
PROC = os.path.join(BASE, "02_Processed_Datasets")
P1_DIR = os.path.join(BASE, "05_Paper1_GradeInflation_ITS_INLA")
os.makedirs(os.path.join(P1_DIR, "00_설계"), exist_ok=True)
os.makedirs(os.path.join(P1_DIR, "01_결과표"), exist_ok=True)
os.makedirs(os.path.join(P1_DIR, "02_그림"), exist_ok=True)

SIDO_MAP = {
    "서울특별시": "서울", "서울시": "서울", "서울": "서울",
    "부산광역시": "부산", "부산시": "부산", "부산": "부산",
    "대구광역시": "대구", "대구시": "대구", "대구": "대구",
    "인천광역시": "인천", "인천시": "인천", "인천": "인천",
    "광주광역시": "광주", "광주시": "광주", "광주": "광주",
    "대전광역시": "대전", "대전시": "대전", "대전": "대전",
    "울산광역시": "울산", "울산시": "울산", "울산": "울산",
    "세종특별자치시": "세종", "세종시": "세종", "세종": "세종",
    "경기도": "경기", "경기": "경기",
    "강원특별자치도": "강원", "강원도": "강원", "강원": "강원",
    "충청북도": "충북", "충북": "충북",
    "충청남도": "충남", "충남": "충남",
    "전북특별자치도": "전북", "전라북도": "전북", "전북": "전북",
    "전라남도": "전남", "전남": "전남",
    "경상북도": "경북", "경북": "경북",
    "경상남도": "경남", "경남": "경남",
    "제주특별자치도": "제주", "제주도": "제주", "제주": "제주",
}

def norm_sem(s):
    s = str(s or "").strip()
    if s in ("1", "1학기"): return 1
    if s in ("2", "2학기"): return 2
    return None

def norm_univ_key(s):
    s = str(s or "").strip()
    s = re.sub(r"\s+", "", s)
    s = re.sub(r"_제2캠퍼스|_제1캠퍼스|_분교|_캠퍼스", "", s)
    return s

def parse_19yr_grade_folder(folder_name, prefix):
    recs = []
    d = os.path.join(RAW_AC, folder_name)
    for fn in sorted(os.listdir(d)):
        if not fn.endswith((".xlsx", ".xls")):
            continue
        m_yr = re.search(r"(20[012]\d)", fn)
        disc_yr = int(m_yr.group(1)) if m_yr else 0
        df = pd.read_excel(os.path.join(d, fn), header=None)
        start_r = None
        for r in range(min(12, len(df))):
            if re.match(r"^20[012]\d(\.0)?$", str(df.iloc[r, 0]).strip()):
                start_r = r; break
        if start_r is None:
            continue
        # Detect legacy 30-col format (2008-2013 disclosures) vs modern 35-col format (2014-2026)
        # Check header row (start_r - 3)
        hdr3 = [str(x).strip() for x in df.iloc[max(0, start_r - 3)].values[:10]]
        is_legacy = ("학교명" in hdr3[1]) or (df.shape[1] <= 31)
        # Dynamically find A+, A0, A- student-count columns from rows (start_r-2, start_r-1)
        r_grade = [str(x).strip() for x in df.iloc[max(0, start_r - 2)].values]
        r_sub = [str(x).strip() for x in df.iloc[max(0, start_r - 1)].values]
        # Forward-fill grade label across 학생수 / 비율(%)
        g_ff = []
        cur = ""
        for v in r_grade:
            if v and v.lower() != "nan":
                cur = v
            g_ff.append(cur)
        a_cnt_cols = [c for c in range(df.shape[1]) if g_ff[c] in ("A+", "A0", "A-") and "학생수" in r_sub[c]]
        if not a_cnt_cols:
            # fallback
            a_cnt_cols = [4, 6, 8] if is_legacy else [9, 11, 13]
        sub = df.iloc[start_r:].copy()
        sub[0] = sub[0].ffill()
        if is_legacy:
            sub[1] = sub[1].ffill()
            for _, row in sub.iterrows():
                yr_m = re.match(r"^(20[012]\d)", str(row[0]).strip())
                if not yr_m: continue
                yr = int(yr_m.group(1))
                sem = norm_sem(row[2])
                if sem not in (1, 2): continue
                sch = str(row[1]).strip()
                if not sch or sch == "nan" or any(k in sch for k in ("합계", "전체", "총계")): continue
                tot = pd.to_numeric(row[3], errors="coerce")
                if pd.isna(tot) or tot <= 0: continue
                a_sum = sum(0.0 if pd.isna(pd.to_numeric(row[c], errors="coerce")) else float(pd.to_numeric(row[c], errors="coerce")) for c in a_cnt_cols)
                if a_sum > tot * 1.01: continue
                recs.append({
                    "year": yr, "semester": sem, "school_type": "대학교", "founding": "", "sido": "",
                    "school": sch, "univ_key": norm_univ_key(sch),
                    f"{prefix}_graded_n": float(tot), f"{prefix}_A_n": float(a_sum),
                    f"{prefix}_A_pct": round(100.0 * a_sum / float(tot), 3), "disc_yr": disc_yr
                })
        else:
            sub[5] = sub[5].ffill()
            sub[1] = sub[1].ffill()
            sub[2] = sub[2].ffill()
            sub[3] = sub[3].ffill()
            for _, row in sub.iterrows():
                yr_m = re.match(r"^(20[012]\d)", str(row[0]).strip())
                if not yr_m: continue
                yr = int(yr_m.group(1))
                sem = norm_sem(row[6])
                if sem not in (1, 2): continue
                sch = str(row[5]).strip()
                if not sch or sch == "nan" or any(k in sch for k in ("합계", "전체", "총계")): continue
                tot = pd.to_numeric(row[7], errors="coerce")
                if pd.isna(tot) or tot <= 0: continue
                a_sum = sum(0.0 if pd.isna(pd.to_numeric(row[c], errors="coerce")) else float(pd.to_numeric(row[c], errors="coerce")) for c in a_cnt_cols)
                if a_sum > tot * 1.01: continue
                recs.append({
                    "year": yr, "semester": sem,
                    "school_type": str(row[1]).strip(),
                    "founding": str(row[2]).strip(),
                    "sido": SIDO_MAP.get(str(row[3]).strip(), str(row[3]).strip()),
                    "school": sch, "univ_key": norm_univ_key(sch),
                    f"{prefix}_graded_n": float(tot), f"{prefix}_A_n": float(a_sum),
                    f"{prefix}_A_pct": round(100.0 * a_sum / float(tot), 3), "disc_yr": disc_yr
                })
    out = pd.DataFrame(recs)
    out = out.sort_values("disc_yr").drop_duplicates(["year", "semester", "univ_key"], keep="last")
    return out

print("[Step 1A] Parsing complete 19-year (38-semester, 2007-2025) Major & GenEd grade panels...", flush=True)
dm = parse_19yr_grade_folder("009_전공과목_성적분포", "major")
dg = parse_19yr_grade_folder("010_교양과목_성적분포", "gened")
print(f"  Major: {dm.shape} ({dm['year'].min()}-{dm['year'].max()}), GenEd: {dg.shape} ({dg['year'].min()}-{dg['year'].max()})")

# Backfill sido & founding for 2007-2012 from 2013-2025 university metadata!
meta_src = dm[dm["sido"] != ""].sort_values("year").drop_duplicates("univ_key", keep="last")[["univ_key", "sido", "founding", "school_type"]]
meta_map_sido = dict(zip(meta_src["univ_key"], meta_src["sido"]))
meta_map_est = dict(zip(meta_src["univ_key"], meta_src["founding"]))

# Also get exact sigungu_cd & ur3 from 12_SNU_CTL_29지표 + 13_SUPER_MASTER
m29 = pd.read_csv(os.path.join(PROC, "12_SNU_CTL_29지표_전국대학_11년슈퍼마스터_2015_2025.csv"))
m29["univ_key"] = m29["school"].apply(norm_univ_key)
sgg_map = dict(zip(m29["univ_key"], m29["sigungu"].fillna("")))
sido_map2 = dict(zip(m29["univ_key"], m29["sido"].fillna("")))

panel38 = pd.merge(
    dm[["year","semester","univ_key","school","sido","founding","school_type","major_graded_n","major_A_n","major_A_pct"]],
    dg[["year","semester","univ_key","gened_graded_n","gened_A_n","gened_A_pct"]],
    on=["year","semester","univ_key"], how="inner"
)
panel38["sido"] = panel38.apply(lambda r: r["sido"] if r["sido"] else (meta_map_sido.get(r["univ_key"], "") or sido_map2.get(r["univ_key"], "")), axis=1)
panel38["founding"] = panel38.apply(lambda r: r["founding"] if r["founding"] else meta_map_est.get(r["univ_key"], ""), axis=1)
panel38["sigungu"] = panel38["univ_key"].map(sgg_map).fillna("")
# Restrict to regular 4-year universities (exclude cyber/industrial anomalies if flagged, keep consistent core)
panel38 = panel38[~panel38["school_type"].str.contains("사이버|방송통신|기술", na=False)].copy()
panel38["capital"] = panel38["sido"].isin(["서울", "인천", "경기"]).astype(int)
panel38["private"] = panel38["founding"].str.contains("사립", na=False).astype(int)
panel38["t"] = (panel38["year"] - 2007) * 2 + panel38["semester"]  # 1..38 (2007-1 .. 2025-2)
panel38["sem_label"] = panel38["year"].astype(str) + "-" + panel38["semester"].astype(str)
panel38["gened_minus_major"] = panel38["gened_A_pct"] - panel38["major_A_pct"]

# Save complete 38-semester archive CSV
out38 = os.path.join(PROC, "14_SNU_CTL_전국대학_전역사_38학기_성적패널_2007_2025.csv")
panel38.to_csv(out38, index=False, encoding="utf-8-sig")
print(f"[SAVED] 14_SNU_CTL_전국대학_전역사_38학기_성적패널_2007_2025.csv -> {panel38.shape}")

# Print 38-semester weighted & unweighted trajectory
t_sem = panel38.groupby(["year", "semester", "t", "sem_label"], as_index=False).agg(
    n_univ=("univ_key", "nunique"),
    major_graded=("major_graded_n", "sum"),
    major_A=("major_A_n", "sum"),
    gened_graded=("gened_graded_n", "sum"),
    gened_A=("gened_A_n", "sum"),
    major_mean=("major_A_pct", "mean"),
    gened_mean=("gened_A_pct", "mean"),
)
t_sem["major_wt_pct"] = 100.0 * t_sem["major_A"] / t_sem["major_graded"]
t_sem["gened_wt_pct"] = 100.0 * t_sem["gened_A"] / t_sem["gened_graded"]
t_sem["cap_gened_wt"] = panel38[panel38["capital"]==1].groupby("t").apply(lambda g: 100.0*g["gened_A_n"].sum()/g["gened_graded_n"].sum()).reindex(t_sem["t"]).values
t_sem["noncap_gened_wt"] = panel38[panel38["capital"]==0].groupby("t").apply(lambda g: 100.0*g["gened_A_n"].sum()/g["gened_graded_n"].sum()).reindex(t_sem["t"]).values
t_sem["cap_major_wt"] = panel38[panel38["capital"]==1].groupby("t").apply(lambda g: 100.0*g["major_A_n"].sum()/g["major_graded_n"].sum()).reindex(t_sem["t"]).values
t_sem["noncap_major_wt"] = panel38[panel38["capital"]==0].groupby("t").apply(lambda g: 100.0*g["major_A_n"].sum()/g["major_graded_n"].sum()).reindex(t_sem["t"]).values
t_sem.to_csv(os.path.join(P1_DIR, "01_결과표", "Table1_P1_38Semester_Trajectory_2007_2025.csv"), index=False, encoding="utf-8-sig")

print("\n=== 19-Year Annual Summary (Weighted A-Grade %, 2007-2025) ===")
yr_s = t_sem.groupby("year").agg(
    n_univ=("n_univ","mean"), major_wt=("major_wt_pct","mean"), gened_wt=("gened_wt_pct","mean"),
    cap_gened=("cap_gened_wt","mean"), noncap_gened=("noncap_gened_wt","mean"), cap_major=("cap_major_wt","mean")
).round(2)
print(yr_s.to_string())

# ==============================================================================
# Step 1B: 38-Semester Interrupted Time-Series (ITS) with TWO Structural Breaks
# Break 1: COVID-19 (t >= 27, 2020-1); Post-COVID Recovery (t >= 31, 2022-1);
# Break 2: Generative AI Era (t >= 35, 2024-1 [primary] & t >= 33, 2023-1 [sensitivity])
# ==============================================================================
print("\n[Step 1B] Fitting 38-Semester Interrupted Time-Series (ITS) & DDD Models (University-Clustered SEs)...")
long_rows = []
for _, r in panel38.iterrows():
    long_rows.append({"univ_key": r["univ_key"], "year": r["year"], "semester": r["semester"], "t": r["t"],
                      "capital": r["capital"], "private": r["private"], "is_gened": 0, "a_pct": r["major_A_pct"], "graded_n": r["major_graded_n"]})
    long_rows.append({"univ_key": r["univ_key"], "year": r["year"], "semester": r["semester"], "t": r["t"],
                      "capital": r["capital"], "private": r["private"], "is_gened": 1, "a_pct": r["gened_A_pct"], "graded_n": r["gened_graded_n"]})
dl = pd.DataFrame(long_rows)
dl["sem2"] = (dl["semester"] == 2).astype(int)
# Period indicators (reference = Pre-COVID 2013-2019 stable baseline, plus full 2007-2025 ITS)
dl["t_c"] = dl["t"] - 26  # centered at 2019-2 (last pre-COVID semester!)
dl["covid_peak"] = dl["year"].isin([2020, 2021]).astype(int)
dl["post_covid"] = dl["year"].isin([2022, 2023]).astype(int)
dl["genai_era"] = dl["year"].isin([2024, 2025]).astype(int)
dl["t_since_2022"] = np.maximum(0, dl["t"] - 30)  # semesters after 2021-2
dl["t_since_2024"] = np.maximum(0, dl["t"] - 34)  # semesters after 2023-2

# Model ITS-1: Full 38-semester (2007-2025) ITS with university FE + clustered SEs
m_its_all = smf.ols(
    "a_pct ~ t_c + covid_peak + post_covid + genai_era + is_gened + covid_peak:is_gened + post_covid:is_gened + genai_era:is_gened + sem2 + C(univ_key)",
    data=dl
).fit(cov_type="cluster", cov_kwds={"groups": dl["univ_key"]})

# Model ITS-2: Direct GenAI (2024-2025) vs Post-COVID Baseline (2022-2023) DDD by Course Type & Capital Region!
dl_recent = dl[dl["year"].between(2022, 2025)].copy()
dl_recent["genai"] = dl_recent["year"].isin([2024, 2025]).astype(int)
m_ddd = smf.ols(
    "a_pct ~ genai * is_gened * capital + sem2 + C(univ_key)",
    data=dl_recent
).fit(cov_type="cluster", cov_kwds={"groups": dl_recent["univ_key"]})

# Model ITS-3: Piecewise linear ITS slope change (Pre-COVID 2013-2019 vs Post-COVID 2022-2023 vs GenAI 2024-2025)
dl_13 = dl[dl["year"] >= 2013].copy()
dl_13["post_2020"] = (dl_13["year"] >= 2020).astype(int)
dl_13["post_2022"] = (dl_13["year"] >= 2022).astype(int)
dl_13["post_2024"] = (dl_13["year"] >= 2024).astype(int)
m_its_slope = smf.ols(
    "a_pct ~ t_c + covid_peak + post_2022 + t_since_2022 + post_2024 + t_since_2024 + is_gened + post_2024:is_gened + sem2 + C(univ_key)",
    data=dl_13
).fit(cov_type="cluster", cov_kwds={"groups": dl_13["univ_key"]})

def extract_coefs(model, name, keep_prefix=("Intercept", "t_", "covid", "post_", "genai", "is_gened", "capital", "sem2")):
    rows = []
    ci = model.conf_int()
    for term in model.params.index:
        if term.startswith("C(univ_key)"): continue
        rows.append({
            "model": name, "term": term, "coef": round(model.params[term], 4),
            "se": round(model.bse[term], 4), "ci_low": round(ci.loc[term, 0], 4),
            "ci_high": round(ci.loc[term, 1], 4), "p_val": round(model.pvalues[term], 6),
            "n_obs": int(model.nobs), "r2": round(model.rsquared, 4)
        })
    return pd.DataFrame(rows)

its_tbl = pd.concat([
    extract_coefs(m_its_all, "ITS1_38Sem_2007_2025_UnivFE"),
    extract_coefs(m_its_slope, "ITS2_PiecewiseSlope_2013_2025_UnivFE"),
    extract_coefs(m_ddd, "DDD_GenAI_vs_PostCOVID_2022_2025"),
], ignore_index=True)
its_tbl.to_csv(os.path.join(P1_DIR, "01_결과표", "Table2_P1_ITS_and_DDD_Models.csv"), index=False, encoding="utf-8-sig")
print("\n=== ITS & DDD Key Results ===")
print(its_tbl[its_tbl["term"] != "Intercept"].to_string(index=False))

# ==============================================================================
# Step 1C: 29-Indicator Confirmatory Institutional Panel (2015-2025) + STRICT VIF <= 10!
# ==============================================================================
print("\n[Step 1C] Running 29-Indicator Confirmatory Institutional Panel (2015-2025) with Strict VIF <= 10 Gate...")
sup = pd.read_csv(os.path.join(PROC, "13_SUPER_MASTER_전국229시군구_교육학습사회경제_2011_2025.csv"))
# Map district-level wage & adult BA+ & urban-rural (ur3) onto m29
sup_sgg = sup.groupby(["sido", "sigungu", "year"], as_index=False).agg(
    ur2=("ur2", "first"), ur3=("ur3", "first"),
    local_wage_mkrw=("wage_res_avg_mkrw", "mean"),
    local_ba_plus_pct=("adult_ba_plus_pct_2025", "mean"),
    local_fiscal_aut=("fiscal_autonomy", "mean"),
)
m29["sido_clean"] = m29["sido"].map(SIDO_MAP).fillna(m29["sido"])
m29_ext = m29.merge(sup_sgg, left_on=["sido_clean", "sigungu", "year"], right_on=["sido", "sigungu", "year"], how="left", suffixes=("", "_sup"))

# Pre-specified theory-driven covariates (from refs_P1_GradeInflation.csv — Playbook 13 §3!)
m29_ext["capital"] = m29_ext["sido_clean"].isin(["서울", "인천", "경기"]).astype(int)
m29_ext["private"] = m29_ext["founding"].astype(str).str.contains("사립", na=False).astype(int)
m29_ext["rural_gun"] = (m29_ext["ur2"] == "Rural").astype(int)
m29_ext["log_exp"] = np.log1p(m29_ext["per_student_exp_mkrw"].clip(lower=0))
m29_ext["log_tuition"] = np.log1p(m29_ext["avg_tuition_mkrw"].clip(lower=0))
m29_ext["log_enrolled"] = np.log1p(m29_ext["enrolled_n"].clip(lower=0))

COVARS_RAW = [
    ("capital", "Capital region (ref: Non-Capital)"),
    ("private", "Private university (ref: National/Public)"),
    ("log_enrolled", "Institution size (log enrolled)"),
    ("fresh_elite_hs_pct", "Admissions selectivity (% elite/autonomous HS)"),
    ("log_exp", "Per-student educational expenditure (log)"),
    ("merit_scholarship_pct", "Merit-based scholarship share (%)"),
    ("fulltime_teaching_pct", "Full-time faculty teaching share (%)"),
    ("small_le20_pct", "Small class share (<=20 students, %)"),
    ("online_courses_n", "Online/remote course offerings (log1p)"),
    ("adjunct_hourly_pay_kkrw", "Adjunct instructor hourly pay"),
    ("sci_papers_per_faculty", "Faculty research intensity (SCI/SCOPUS per faculty)"),
]
# Check exact column name for remote/online courses in m29
if "online_courses_n" not in m29_ext.columns:
    oc = [c for c in m29_ext.columns if "remote" in c.lower() or "online" in c.lower() or "distance" in c.lower()]
    if oc:
        m29_ext["online_courses_n"] = np.log1p(m29_ext[oc[0]].clip(lower=0))
    else:
        COVARS_RAW = [x for x in COVARS_RAW if x[0] != "online_courses_n"]
else:
    m29_ext["online_courses_n"] = np.log1p(m29_ext["online_courses_n"].clip(lower=0))

# Standardize continuous covariates (1 SD) on complete-case panel
cont_cols = [c for c, _ in COVARS_RAW if c not in ("capital", "private")]
p1_df = m29_ext.dropna(subset=["gened_A_pct", "major_A_pct"] + [c for c, _ in COVARS_RAW]).copy()
for c in cont_cols:
    p1_df[f"z_{c}"] = (p1_df[c] - p1_df[c].mean()) / p1_df[c].std()

x_cols = ["capital", "private"] + [f"z_{c}" for c in cont_cols]
# STRICT VIF <= 10 CHECK (Playbook 13 §3b!)
X_vif = sm.add_constant(p1_df[x_cols])
vif_rows = []
for i, col in enumerate(x_cols):
    v = variance_inflation_factor(X_vif.values, i + 1)
    vif_rows.append({"variable": col, "vif": round(float(v), 3), "pass_le10": bool(v <= 10.0)})
vif_df = pd.DataFrame(vif_rows)
vif_df.to_csv(os.path.join(P1_DIR, "00_설계", "G01_VIF_Audit_P1.csv"), index=False, encoding="utf-8-sig")
print("\n=== Paper 1 Strict VIF <= 10 Gate ===")
print(vif_df.to_string(index=False))
assert vif_df["pass_le10"].all(), "VIF > 10 violation!"

# Fit confirmatory models for GenEd A%, Major A%, and GenEd-Major Gap (with Year FE & University-Clustered SEs)
p1_df["gened_major_gap"] = p1_df["gened_A_pct"] - p1_df["major_A_pct"]
rhs = " + ".join(x_cols) + " + C(year)"
conf_res = []
for dep, label in [("gened_A_pct", "Model1_GenEd_AGrade_29Ind"),
                   ("major_A_pct", "Model2_Major_AGrade_29Ind"),
                   ("gened_major_gap", "Model3_GenEd_Minus_Major_Gap")]:
    mod = smf.ols(f"{dep} ~ {rhs}", data=p1_df).fit(cov_type="cluster", cov_kwds={"groups": p1_df["univ_key"]})
    ci = mod.conf_int()
    for term in x_cols:
        conf_res.append({
            "model": label, "term": term, "coef": round(mod.params[term], 3),
            "se": round(mod.bse[term], 3), "ci_low": round(ci.loc[term, 0], 3),
            "ci_high": round(ci.loc[term, 1], 3), "p_val": round(mod.pvalues[term], 5),
            "n_obs": int(mod.nobs), "n_univ": int(p1_df["univ_key"].nunique()), "r2": round(mod.rsquared, 4)
        })
conf_df = pd.DataFrame(conf_res)
conf_df.to_csv(os.path.join(P1_DIR, "01_결과표", "Table3_P1_29Indicator_Confirmatory_Models.csv"), index=False, encoding="utf-8-sig")
print(f"\n=== Paper 1 29-Indicator Confirmatory Panel (N={len(p1_df)}, {p1_df['univ_key'].nunique()} univs, Max VIF={vif_df['vif'].max():.2f}) ===")
print(conf_df[conf_df["model"] == "Model1_GenEd_AGrade_29Ind"].to_string(index=False))
print("\n--- GenEd minus Major Gap ---")
print(conf_df[conf_df["model"] == "Model3_GenEd_Minus_Major_Gap"].to_string(index=False))
