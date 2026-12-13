import os, glob, re, warnings
import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")

BASE = os.environ.get("SNU_CTL_BASE", ".")
RAW = os.path.join(BASE, "01_Raw_Data")
PROC = os.path.join(BASE, "02_Processed_Datasets")

def clean_num(s):
    return pd.to_numeric(s.astype(str).str.replace(",", "").str.replace("%", "").str.strip(), errors="coerce")

def norm_univ(s):
    return str(s).strip().replace(" ", "")

def read_grade_folder(folder_path, prefix):
    rows = []
    for fp in sorted(glob.glob(os.path.join(folder_path, "*.xls*"))):
        m_yr = re.search(r"(20[012]\d)", os.path.basename(fp))
        disc_yr = int(m_yr.group(1)) if m_yr else None
        try:
            raw = pd.read_excel(fp, header=None)
        except Exception:
            continue
        hdr_idx = None
        for i in range(min(12, len(raw))):
            vals = [str(x) for x in raw.iloc[i].values]
            if any("기준연도" in v for v in vals) or any("학교명" in v or v.strip() == "학교" for v in vals):
                hdr_idx = i; break
        if hdr_idx is None:
            continue
        data_start = hdr_idx + 1
        for i in range(hdr_idx + 1, min(hdr_idx + 8, len(raw))):
            v0 = str(raw.iloc[i, 0]).strip()
            if re.match(r"^20[012]\d(\.0)?$", v0):
                data_start = i; break
        hdr_block = raw.iloc[hdr_idx:data_start].copy().ffill(axis=1)
        col_names = []
        for c in range(raw.shape[1]):
            parts = []
            for r in range(hdr_block.shape[0]):
                v = str(hdr_block.iloc[r, c]).replace("\n", " ").strip()
                if v and v.lower() != "nan" and (not parts or parts[-1] != v):
                    parts.append(v)
            col_names.append(" | ".join(parts))
        df = raw.iloc[data_start:].copy()
        df.columns = [f"C{i}__{n}" for i, n in enumerate(col_names)]

        yr_col = df.columns[0]
        sch_col = next((c for c in df.columns[:7] if c.split("__",1)[-1].split("|")[-1].strip() in ("학교명","학교") or "학교명" in c), df.columns[5])
        reg_col = next((c for c in df.columns[:7] if "지역" in c), None)
        est_col = next((c for c in df.columns[:7] if "설립" in c), None)
        kind_col = next((c for c in df.columns[:7] if "학교종류" in c), None)

        df["year"] = clean_num(df[yr_col]).ffill()
        if df["year"].isna().all() and disc_yr:
            df["year"] = disc_yr - 1
        df = df[df["year"].between(2006, 2026)].copy()
        df["year"] = df["year"].astype(int)
        df["school"] = df[sch_col].astype(str).str.strip()
        df["univ_key"] = df["school"].apply(norm_univ)
        df = df[(df["univ_key"].str.len() > 1) & (~df["univ_key"].isin(["nan","합계","총계","소계","평균"]))].copy()

        # Detect 1학기 & 2학기 A-grade (A+ and A or A학점) & total graded students
        # Note: Some historical years (2008-2013) report semester as a column OR side-by-side 1학기/2학기 columns!
        sem_col = next((c for c in df.columns[:10] if "학기" in c and not any(k in c for k in ["A+","A0","B+","재학생","이수"])), None)

        if sem_col is not None:
            # Long format: one row per (school, semester)
            c_tot = next((c for c in df.columns if any(k in c for k in ["합계", "계(", "총", "이수인원", "재학생", "평가인원"]) and "비율" not in c and "A" not in c), None)
            a_cols = [c for c in df.columns if (re.search(r"A\+|A0|A\s*\(|A학점|A\s*$", c.split("|")[-1].strip()) or "A이상" in c or "90" in c) and "비율" not in c and "%" not in c]
            a_pct_cols = [c for c in df.columns if ("A+" in c or "A0" in c or "A이상" in c or "90점" in c) and ("비율" in c or "%" in c)]
            for _, r in df.iterrows():
                sv = str(r[sem_col])
                sem = 1 if "1" in sv else (2 if "2" in sv else None)
                if sem is None: continue
                if a_pct_cols:
                    apct = np.nansum([pd.to_numeric(str(r[c]).replace(",","").replace("%",""), errors="coerce") for c in a_pct_cols])
                elif c_tot and a_cols:
                    tot = pd.to_numeric(str(r[c_tot]).replace(",",""), errors="coerce")
                    anum = np.nansum([pd.to_numeric(str(r[c]).replace(",",""), errors="coerce") for c in a_cols])
                    apct = 100.0 * anum / tot if (pd.notna(tot) and tot > 0) else np.nan
                else:
                    continue
                if pd.notna(apct) and 0 <= apct <= 100:
                    rows.append({
                        "year": int(r["year"]), "semester": sem, "univ_key": r["univ_key"], "school": r["school"],
                        "region": str(r[reg_col]).strip() if reg_col else "",
                        "est": str(r[est_col]).strip() if est_col else "",
                        "kind": str(r[kind_col]).strip() if kind_col else "",
                        f"{prefix}_a_pct": float(apct),
                        "src_disc_yr": disc_yr
                    })
        else:
            # Wide format: 1학기 cols and 2학기 cols
            for sem, skey in [(1, "1학기"), (2, "2학기")]:
                scols = [c for c in df.columns if skey in c]
                if not scols:
                    continue
                # Find A+ and A0 (or 90점 이상 / A학점) percentage columns
                ap_pct = [c for c in scols if any(k in c for k in ["A+", "A0", "A-", "A이상", "90"]) and ("%" in c or "비율" in c or "A+" in c or "A0" in c)]
                # Check if columns are counts or percentages by median
                # Specifically in academyinfo 2016-2026: cols under 1학기 are: 이수인원(or 강좌수), A+, A0, B+, B0, ... (usually percentages summing ~100!)
                a_only = [c for c in scols if re.search(r"(A\+|A0|A\b|90\s*~\s*100|90점)", c) and "인원" not in c and "강좌" not in c]
                if not a_only:
                    continue
                vals = df[a_only].apply(clean_num)
                # Verify scale: if median sum <= 100.5, these are percentages!
                s_sum = vals.sum(axis=1, min_count=1)
                med_s = s_sum.dropna().median()
                if pd.isna(med_s): continue
                if med_s > 105:
                    # Counts: divide by total in scols
                    c_tot = next((c for c in scols if any(k in c for k in ["계", "합계", "총", "인원"]) and c not in a_only), None)
                    if not c_tot: continue
                    s_sum = 100.0 * s_sum / clean_num(df[c_tot]).replace(0, np.nan)
                for idx_r, apct in s_sum.items():
                    if pd.notna(apct) and 0 <= apct <= 100:
                        r = df.loc[idx_r]
                        rows.append({
                            "year": int(r["year"]), "semester": sem, "univ_key": r["univ_key"], "school": r["school"],
                            "region": str(r[reg_col]).strip() if reg_col else "",
                            "est": str(r[est_col]).strip() if est_col else "",
                            "kind": str(r[kind_col]).strip() if kind_col else "",
                            f"{prefix}_a_pct": float(apct),
                            "src_disc_yr": disc_yr
                        })
    out = pd.DataFrame(rows)
    if len(out):
        # Keep latest disclosure per (year, semester, univ_key)
        out = out.sort_values("src_disc_yr").drop_duplicates(["year", "semester", "univ_key"], keep="last")
    return out

print("Parsing 19-year (2008-2026 disclosures) 4-year Major & GenEd grade distributions...", flush=True)
d_maj = read_grade_folder(os.path.join(RAW, "academyinfo_bulk", "009_전공과목_성적분포"), "major")
d_gen = read_grade_folder(os.path.join(RAW, "academyinfo_bulk", "010_교양과목_성적분포"), "gened")
print(f"  Major parsed: {d_maj.shape}, yrs={sorted(d_maj['year'].unique()) if len(d_maj) else []}")
print(f"  GenEd parsed: {d_gen.shape}, yrs={sorted(d_gen['year'].unique()) if len(d_gen) else []}")

if len(d_maj) and len(d_gen):
    sem_panel = pd.merge(
        d_maj[["year","semester","univ_key","school","region","est","kind","major_a_pct"]],
        d_gen[["year","semester","univ_key","gened_a_pct"]],
        on=["year","semester","univ_key"], how="outer"
    )
    sem_panel["sem_index"] = (sem_panel["year"] - sem_panel["year"].min()) * 2 + sem_panel["semester"]
    sem_panel["sem_label"] = sem_panel["year"].astype(str) + "-" + sem_panel["semester"].astype(str)
    sem_panel["capital"] = sem_panel["region"].isin(["서울","인천","경기"]).astype(int)
    sem_panel["private"] = sem_panel["est"].str.contains("사립", na=False).astype(int)
    out_fp = os.path.join(PROC, "14_SNU_CTL_전국대학_전역사_학기별성적패널_2007_2025.csv")
    sem_panel.to_csv(out_fp, index=False, encoding="utf-8-sig")
    print(f"[SAVED] {os.path.basename(out_fp)}: {sem_panel.shape}")
    # Print annual summary to inspect historical trajectory!
    yr_sum = sem_panel.groupby("year").agg(
        n_obs=("univ_key","count"),
        major_a=("major_a_pct","mean"),
        gened_a=("gened_a_pct","mean"),
    ).round(2)
    print("\n=== Full Historical Trajectory of 4-Year University A-Grade Share ===")
    print(yr_sum.to_string())
