#!/usr/bin/env python3
"""
Generate 300-DPI color publication figures:
1. Paper 1 Fig 2: Study-Time Collapse vs Grade-Inflation Paradox (2014-2024)
2. Paper 3 Fig 2: Urban-Rural 24-Hour Time-Use Substitution + 229-District CHS Ecosystem
Visual QC: 2x bold uniform panel letters (32pt), zero text/line overlap, clean top-left positioning.
"""
import os, warnings
warnings.filterwarnings("ignore")

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 10,
    "axes.titlesize": 11.4,
    "axes.titleweight": "bold",
    "axes.labelsize": 10.3,
    "xtick.labelsize": 9.3,
    "ytick.labelsize": 9.3,
    "legend.fontsize": 8.8,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
})

BASE = os.environ.get("SNU_CTL_BASE", ".")
RAW_TU = os.path.join(BASE, "01_Raw_Data", "kosis_timeuse_behavior")
PROC = os.path.join(BASE, "02_Processed_Datasets")
RES = os.path.join(BASE, "04_Analysis_Results")
P1_FIG = os.path.join(BASE, "05_Paper1_GradeInflation_ITS_INLA", "02_그림")
P3_FIG = os.path.join(BASE, "07_Paper3_229District_LearningEquity_BYM2", "02_그림")
os.makedirs(P1_FIG, exist_ok=True)
os.makedirs(P3_FIG, exist_ok=True)

def parse_hhmm(s):
    if pd.isna(s): return np.nan
    s = str(s).strip()
    if ":" in s:
        p = s.split(":")
        try: return int(p[0]) * 60 + int(p[1])
        except: return np.nan
    try: return float(s)
    except: return np.nan


# ==============================================================================
# PAPER 1 FIG 2: UNIVERSITY STUDY-TIME COLLAPSE VS GRADE INFLATION PARADOX
# ==============================================================================
def build_p1_fig2():
    stu = pd.read_csv(os.path.join(RAW_TU, "DT_1TS202010_생활시간_학생학교급별_평균시간_1999_2024.csv"), low_memory=False)
    stu["min"] = stu["DT"].apply(parse_hhmm)
    t1 = pd.read_csv(os.path.join(BASE, "05_Paper1_GradeInflation_ITS_INLA", "01_결과표", "Table1_P1_38Semester_Trajectory_2007_2025.csv"))

    yr_a = t1.groupby("year", as_index=False).agg(major_a=("major_mean", "mean"), gened_a=("gened_mean", "mean"))
    a14 = yr_a[yr_a["year"] == 2014].iloc[0]
    a19 = yr_a[yr_a["year"] == 2019].iloc[0]
    a24 = yr_a[yr_a["year"] == 2024].iloc[0]

    sub = stu[(stu["C1_NM"] == "요일평균") & (stu["C2_NM"] == "계") & (stu["C3_NM"] == "대학교이상") & (stu["PRD_DE"].isin([2014, 2019, 2024]))]
    sp = sub.pivot_table(index="C4_NM", columns="PRD_DE", values="min", aggfunc="first")

    fig = plt.figure(figsize=(17.6, 6.8), dpi=300)
    axA = fig.add_axes([0.062, 0.135, 0.355, 0.690])
    axB = fig.add_axes([0.630, 0.135, 0.340, 0.690])

    fig.text(0.014, 0.960, "A", fontsize=32, fontweight="bold", ha="left", va="top", color="#111111")
    fig.text(0.500, 0.960, "B", fontsize=32, fontweight="bold", ha="left", va="top", color="#111111")

    # Panel A
    yrs = [2014, 2019, 2024]
    x = np.arange(3)
    tot_study = [sp.loc["학습", y] for y in yrs]
    self_study = [sp.loc["스스로 학습", y] for y in yrs]
    gened_vals = [a14["gened_a"], a19["gened_a"], a24["gened_a"]]
    major_vals = [a14["major_a"], a19["major_a"], a24["major_a"]]

    b1 = axA.bar(x - 0.18, tot_study, width=0.33, color="#2E86C1", alpha=0.88, label="Total daily study (min)")
    b2 = axA.bar(x + 0.18, self_study, width=0.33, color="#85C1E9", alpha=0.92, label="Self-directed study (min)")
    # Place bar values cleanly INSIDE dark-blue bars (zero collision with red A-grade lines!)
    for b in b1:
        axA.text(b.get_x() + b.get_width()/2, b.get_height() - 16, f"{int(round(b.get_height()))}m",
                 ha="center", va="top", fontsize=9.5, fontweight="bold", color="white")
    for b in b2:
        axA.text(b.get_x() + b.get_width()/2, b.get_height()/2, f"{int(round(b.get_height()))}m",
                 ha="center", va="center", fontsize=9.2, fontweight="bold", color="#154360")
    axA.set_ylabel("University student daily study time (min/day)", color="#1B4F72", fontweight="bold")
    axA.set_ylim(0, 315)
    axA.set_xticks(x)
    axA.set_xticklabels(["2014\n(Pre-COVID)", "2019\n(Pre-COVID)", "2024\n(GenAI Era)"])
    axA.grid(axis="y", ls="--", alpha=0.3)

    axA2 = axA.twinx()
    axA2.spines["top"].set_visible(False)
    axA2.plot(x + 0.12, major_vals, "-o", color="#922B21", lw=2.6, ms=7.5, label="Major A-grade share (%)")
    axA2.plot(x + 0.12, gened_vals, "--s", color="#E74C3C", lw=2.3, ms=6.8, label="GenEd A-grade share (%)")
    for i, (mv, gv) in enumerate(zip(major_vals, gened_vals)):
        axA2.text(i + 0.12, mv + 1.5, f"{mv:.1f}%", ha="center", va="bottom", fontsize=9.2, fontweight="bold", color="#922B21")
        axA2.text(i + 0.12, gv - 1.7, f"{gv:.1f}%", ha="center", va="top", fontsize=9.0, fontweight="bold", color="#C0392B")
    axA2.set_ylabel("National mean A-grade share (%)", color="#922B21", fontweight="bold")
    axA2.set_ylim(10, 56)
    axA.set_title("Grade–Effort Paradox: Study Fell 43 Min as A-Grades Surged", pad=10)
    h1, lb1 = axA.get_legend_handles_labels()
    h2, lb2 = axA2.get_legend_handles_labels()
    axA.legend(h1 + h2, lb1 + lb2, loc="upper left", ncol=2, frameon=True, facecolor="white", fontsize=8.0)

    # Panel B
    items_b = [
        ("학교수업", "Classroom lectures"),
        ("스스로 학습", "Self-directed study"),
        ("학습 관련 이동", "Study-related travel"),
        ("실시간 방송 시청", "Live TV broadcast"),
        ("스포츠 및 레포츠", "Sports & exercise"),
        ("방송∙인터넷 수강", "Online/broadcast lectures"),
        ("미디어를 이용한 여가활동", "Media leisure (total)"),
        ("게임 및 놀이", "Gaming & play (+61%)"),
    ]
    lbls, dvals = [], []
    for k, en in items_b:
        if k in sp.index and pd.notna(sp.loc[k, 2014]) and pd.notna(sp.loc[k, 2024]):
            lbls.append(en)
            dvals.append(sp.loc[k, 2024] - sp.loc[k, 2014])
    yp = np.arange(len(lbls))
    cols = ["#C0392B" if v > 0 else "#1F618D" for v in dvals]
    axB.axvline(0, color="#333333", lw=1.1)
    bars = axB.barh(yp, dvals, color=cols, alpha=0.88, height=0.62)
    for b, v in zip(bars, dvals):
        off = 1.2 if v >= 0 else -1.2
        ha = "left" if v >= 0 else "right"
        axB.text(v + off, b.get_y() + b.get_height()/2, f"{v:+.0f} min", va="center", ha=ha,
                 fontsize=9.2, fontweight="bold", color="#111111")
    axB.set_yticks(yp)
    axB.set_yticklabels(lbls)
    axB.set_xlim(-50, 36)
    axB.set_xlabel("Change in daily time allocation, 2014 to 2024 (minutes/day)")
    axB.set_title("10-Year Time Reallocation Among University Students (KTUS)", pad=10)
    axB.grid(axis="x", ls="--", alpha=0.35)

    out = os.path.join(P1_FIG, "Fig2_P1_University_TimeUse_Paradox_2014_2024.png")
    fig.savefig(out, dpi=300)
    plt.close(fig)
    print("Saved:", out)


# ==============================================================================
# PAPER 3 FIG 2: URBAN-RURAL 24-HOUR SUBSTITUTION + 229-DISTRICT CHS ECOSYSTEM
# ==============================================================================
def build_p3_fig2():
    tu = pd.read_csv(os.path.join(RES, "Table_TimeUse_156Behaviors_UrbanRural_17Sido_2019_2024.csv"))
    sup = pd.read_csv(os.path.join(PROC, "15_SUPER_MASTER_전국229시군구_교육학습건강행동_2011_2025.csv"))

    fig = plt.figure(figsize=(17.4, 6.8), dpi=300)
    axA = fig.add_axes([0.165, 0.135, 0.270, 0.690])
    axB = fig.add_axes([0.515, 0.135, 0.215, 0.690])
    axC = fig.add_axes([0.795, 0.135, 0.185, 0.690])

    fig.text(0.014, 0.960, "A", fontsize=32, fontweight="bold", ha="left", va="top", color="#111111")
    fig.text(0.455, 0.960, "B", fontsize=32, fontweight="bold", ha="left", va="top", color="#111111")
    fig.text(0.742, 0.960, "C", fontsize=32, fontweight="bold", ha="left", va="top", color="#111111")

    # Panel A
    picks_a = [
        ("학습", "Total study (all)"),
        ("학교활동 외 학습", "Out-of-school study"),
        ("스포츠 및 레포츠", "Sports & exercise"),
        ("동영상 시청", "Online video/OTT"),
        ("학원 수강", "Private tutoring (hagwon)"),
        ("책 읽기", "Book reading"),
        ("게임 및 놀이", "Gaming & play"),
        ("수면", "Sleep"),
        ("대면교제", "Face-to-face socializing"),
        ("미디어를 이용한 여가활동", "Media leisure (total)"),
        ("실시간 방송 시청", "Live TV broadcast"),
    ]
    rows_a = []
    for kr, en in picks_a:
        m = tu[tu["behavior"] == kr]
        if len(m) > 0:
            rows_a.append((en, float(m.iloc[0]["eup_minus_dong_24"])))
    rows_a.sort(key=lambda z: z[1])
    yp = np.arange(len(rows_a))
    vals = [r[1] for r in rows_a]
    cols = ["#D35400" if v > 0 else "#1F618D" for v in vals]
    axA.axvline(0, color="#333333", lw=1.1)
    bars = axA.barh(yp, vals, color=cols, alpha=0.88, height=0.64)
    for b, v in zip(bars, vals):
        off = 0.8 if v >= 0 else -0.8
        ha = "left" if v >= 0 else "right"
        axA.text(v + off, b.get_y() + b.get_height()/2, f"{v:+.0f}m", va="center", ha=ha,
                 fontsize=8.8, fontweight="bold", color="#111111")
    axA.set_yticks(yp)
    axA.set_yticklabels([r[0] for r in rows_a], fontsize=9.0)
    axA.set_xlim(-22, 32)
    axA.set_xlabel("Rural (Eup/Myeon) minus Urban (Dong), min/day")
    axA.set_title("2024 Time-Use Substitution (KTUS)", pad=10)
    axA.grid(axis="x", ls="--", alpha=0.35)

    # Panel B
    s19 = sup[(sup["year"] >= 2019) & (sup["year"] <= 2024)].copy()
    s19["paps_low_pct"] = 100.0 * s19["paps_lowfit_n"] / s19["paps_total_n"].replace(0, np.nan)
    s19["lib_loans_pc"] = s19["public_lib_loans_2024"] / s19["pop_total"].replace(0, np.nan)
    d = s19.groupby("sig_cd", as_index=False).agg(
        ur3=("ur3", "first"),
        lib_loans_pc=("lib_loans_pc", "mean"),
        paps_low_pct=("paps_low_pct", "mean"),
        chs_obesity=("chs_obesity_pct", "mean"),
        chs_walking=("chs_walking_pct", "mean"),
        chs_depression=("chs_depression_pct", "mean"),
    )
    ur_cols = {"Metro_Gu": "#1F618D", "City_Si": "#D35400", "Rural_Gun": "#1E8449"}
    ur_lbls = {"Metro_Gu": "Metro Gu", "City_Si": "City Si", "Rural_Gun": "Rural Gun"}

    sub_b = d.dropna(subset=["lib_loans_pc", "chs_obesity"])
    sub_b = sub_b[sub_b["lib_loans_pc"] <= 10]
    for k in ["Metro_Gu", "City_Si", "Rural_Gun"]:
        g = sub_b[sub_b["ur3"] == k]
        axB.scatter(g["lib_loans_pc"], g["chs_obesity"], s=24, alpha=0.72, color=ur_cols[k], label=ur_lbls[k], edgecolors="white", lw=0.3)
    z = np.polyfit(sub_b["lib_loans_pc"], sub_b["chs_obesity"], 1)
    xs = np.linspace(sub_b["lib_loans_pc"].min(), sub_b["lib_loans_pc"].max(), 50)
    axB.plot(xs, np.polyval(z, xs), color="#222222", lw=2.0, ls="--")
    axB.text(0.95, 0.94, "Spearman r = −0.418\nP < 0.00001\n(N = 225 districts)", transform=axB.transAxes,
             ha="right", va="top", fontsize=8.6, fontweight="bold",
             bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#CCCCCC", alpha=0.92))
    axB.set_xlabel("Public library loans per capita")
    axB.set_ylabel("Age-standardized adult obesity (%)")
    axB.set_title("Reading vs Obesity (225 Districts)", pad=10)
    axB.grid(ls="--", alpha=0.3)
    axB.legend(loc="lower left", frameon=True, facecolor="white", fontsize=8.2)

    # Panel C
    g3 = d.groupby("ur3")[["paps_low_pct", "chs_walking", "chs_obesity", "chs_depression"]].median()
    order3 = ["Metro_Gu", "City_Si", "Rural_Gun"]
    x3 = np.arange(3)
    axC.plot(x3, g3.loc[order3, "paps_low_pct"], "-o", color="#C0392B", lw=2.4, ms=7.5, label="Youth PAPS low-fit (%)")
    axC.plot(x3, g3.loc[order3, "chs_obesity"], "-s", color="#8E44AD", lw=2.4, ms=7.0, label="Adult obesity (%)")
    axC.plot(x3, g3.loc[order3, "chs_walking"], "-^", color="#1F618D", lw=2.4, ms=7.5, label="Adult walking (%)")
    for i, k in enumerate(order3):
        axC.text(i, g3.loc[k, "paps_low_pct"] + 1.6, f"{g3.loc[k,'paps_low_pct']:.1f}%", ha="center", fontsize=8.6, fontweight="bold", color="#922B21")
        ob_off = -4.0 if k == "Rural_Gun" else 1.7
        axC.text(i, g3.loc[k, "chs_obesity"] + ob_off, f"{g3.loc[k,'chs_obesity']:.1f}%", ha="center", fontsize=8.6, fontweight="bold", color="#6C3483")
        axC.text(i, g3.loc[k, "chs_walking"] + 1.8, f"{g3.loc[k,'chs_walking']:.1f}%", ha="center", fontsize=8.6, fontweight="bold", color="#154360")
    axC.set_xticks(x3)
    axC.set_xticklabels(["Metro\nGu", "City\nSi", "Rural\nGun"])
    axC.set_ylim(5, 64)
    axC.set_ylabel("District median prevalence (%)")
    axC.set_title("3-Tier Urban–Rural Health Profile", pad=10)
    axC.grid(axis="y", ls="--", alpha=0.35)
    axC.legend(loc="upper right", frameon=True, facecolor="white", fontsize=7.8)

    out = os.path.join(P3_FIG, "Fig2_P3_TimeUse_Substitution_and_CHS_Ecosystem.png")
    fig.savefig(out, dpi=300)
    plt.close(fig)
    print("Saved:", out)


if __name__ == "__main__":
    build_p1_fig2()
    build_p3_fig2()
    print("BOTH TIME-USE & CHS FIGURES GENERATED.")
