#!/usr/bin/env python3
"""
Generate 300-DPI color publication figures for SNU CTL Papers 1, 2, and 3.
Visual QC: 2x bold uniform panel letters (A-D, 32pt), zero overlap, explicit axes boxes, prominent North arrows.
"""
import os, warnings
warnings.filterwarnings("ignore")

import numpy as np
import pandas as pd
import geopandas as gpd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.lines as mlines
from matplotlib.colors import Normalize
from matplotlib.cm import ScalarMappable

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
PROC = os.path.join(BASE, "02_Processed_Datasets")
P1_DIR = os.path.join(BASE, "05_Paper1_GradeInflation_ITS_INLA")
P2_DIR = os.path.join(BASE, "06_Paper2_Attrition_UrbanRural_INLA")
P3_DIR = os.path.join(BASE, "07_Paper3_229District_LearningEquity_BYM2")
for d in [P1_DIR, P2_DIR, P3_DIR]:
    os.makedirs(os.path.join(d, "02_그림"), exist_ok=True)

GPKG = os.environ.get("KOREA_SIGUNGU_GPKG", "data/sigungu_229.gpkg")

def add_north_arrow_and_scalebar(ax, gdf_bounds, scale_km=100):
    minx, miny, maxx, maxy = gdf_bounds
    w, h = maxx - minx, maxy - miny
    nx, ny0, ny1 = minx + w * 0.94, miny + h * 0.72, miny + h * 0.89
    ax.annotate("", xy=(nx, ny1), xytext=(nx, ny0),
                arrowprops=dict(arrowstyle="-|>,head_width=0.72,head_length=1.05", lw=3.0, color="#111111"), zorder=10)
    ax.text(nx, ny1 + h * 0.025, "N", ha="center", va="bottom", fontsize=17, fontweight="bold", color="#111111", zorder=10)
    sx0, sy0, sm = minx + w * 0.03, miny + h * 0.04, scale_km * 1000.0
    ax.plot([sx0, sx0 + sm], [sy0, sy0], color="#111111", lw=2.8, solid_capstyle="butt", zorder=10)
    ax.plot([sx0, sx0], [sy0 - h*0.014, sy0 + h*0.014], color="#111111", lw=2.0, zorder=10)
    ax.plot([sx0 + sm, sx0 + sm], [sy0 - h*0.014, sy0 + h*0.014], color="#111111", lw=2.0, zorder=10)
    ax.text(sx0 + sm / 2.0, sy0 + h * 0.022, f"{scale_km} km", ha="center", va="bottom", fontsize=10.5, fontweight="bold", color="#111111", zorder=10)


# ==============================================================================
# FIGURE 1: PAPER 1 — 38-Semester Grade Inflation ITS + 29-Indicator Panel + INLA
# ==============================================================================
def build_fig1_p1():
    t1 = pd.read_csv(os.path.join(P1_DIR, "01_결과표", "Table1_P1_38Semester_Trajectory_2007_2025.csv"))
    t3 = pd.read_csv(os.path.join(P1_DIR, "01_결과표", "Table3_P1_29Indicator_Confirmatory_Models.csv"))
    t4 = pd.read_csv(os.path.join(P1_DIR, "01_결과표", "Table4_P1_INLA_Sensitivity_FixedEffects.csv"))

    t1 = t1.sort_values(["year", "semester"]).reset_index(drop=True)
    t1["x"] = np.arange(len(t1))

    fig = plt.figure(figsize=(16.4, 11.2), dpi=300)
    axA = fig.add_axes([0.070, 0.560, 0.900, 0.345])
    axB = fig.add_axes([0.195, 0.075, 0.295, 0.340])
    axC = fig.add_axes([0.675, 0.075, 0.295, 0.340])

    fig.text(0.016, 0.970, "A", fontsize=32, fontweight="bold", ha="left", va="top", color="#111111")
    fig.text(0.016, 0.470, "B", fontsize=32, fontweight="bold", ha="left", va="top", color="#111111")
    fig.text(0.515, 0.470, "C", fontsize=32, fontweight="bold", ha="left", va="top", color="#111111")

    # --- Panel A ---
    idx_cov0 = t1.index[(t1["year"] == 2020) & (t1["semester"] == 1)][0]
    idx_cov1 = t1.index[(t1["year"] == 2021) & (t1["semester"] == 2)][0]
    idx_post0 = t1.index[(t1["year"] == 2022) & (t1["semester"] == 1)][0]
    idx_post1 = t1.index[(t1["year"] == 2023) & (t1["semester"] == 2)][0]
    idx_ai0 = t1.index[(t1["year"] == 2024) & (t1["semester"] == 1)][0]
    idx_ai1 = len(t1) - 1

    axA.axvspan(idx_cov0 - 0.5, idx_cov1 + 0.5, color="#FADBD8", alpha=0.55, label="COVID-19 Peak (2020–2021)")
    axA.axvspan(idx_post0 - 0.5, idx_post1 + 0.5, color="#D6EAF8", alpha=0.55, label="Post-COVID Normalization (2022–2023)")
    axA.axvspan(idx_ai0 - 0.5, idx_ai1 + 0.5, color="#FCF3CF", alpha=0.75, label="Generative AI Era (2024–2025)")

    axA.plot(t1["x"], t1["major_mean"], "-o", color="#1B4F72", lw=2.3, ms=5.0, label="Major courses (% A-grade)")
    axA.plot(t1["x"], t1["gened_mean"], "-s", color="#C0392B", lw=2.3, ms=4.8, label="General education courses (% A-grade)")

    axA.annotate("COVID-19 surge\n(+18.47 pp, P < 0.001)",
                 xy=(idx_cov0, t1.loc[idx_cov0, "major_mean"]),
                 xytext=(idx_cov0 - 9.2, 57.5),
                 fontsize=9.4, fontweight="bold", color="#922B21",
                 arrowprops=dict(arrowstyle="->", color="#922B21", lw=1.3))
    axA.annotate("Normalization\n(−0.88 pp/sem,\nP = 0.0001)",
                 xy=(idx_post1, t1.loc[idx_post1, "gened_mean"]),
                 xytext=(idx_post0 - 1.8, 24.8),
                 fontsize=9.2, fontweight="bold", color="#1F618D",
                 arrowprops=dict(arrowstyle="->", color="#1F618D", lw=1.3))
    axA.annotate("GenAI reversal\n(+1.67 pp jump &\n+1.68 pp/sem, P < 1e−6)",
                 xy=(idx_ai1, t1.loc[idx_ai1, "gened_mean"]),
                 xytext=(idx_ai0 - 4.2, 60.0),
                 fontsize=9.2, fontweight="bold", color="#7D6608",
                 arrowprops=dict(arrowstyle="->", color="#7D6608", lw=1.3))

    xticks = [i for i, r in t1.iterrows() if r["semester"] == 1 and (r["year"] % 2 == 1 or r["year"] == 2024)]
    axA.set_xticks(xticks)
    axA.set_xticklabels([f"{int(t1.loc[i,'year'])}-1" for i in xticks])
    axA.set_ylim(22, 69)
    axA.set_xlim(-0.8, len(t1) - 0.2)
    axA.set_ylabel("Mean A-grade share (%)")
    axA.set_xlabel("Academic Year–Semester (38 consecutive semesters, 2007–2025; N = 7,853 university-semesters)")
    axA.set_title("National 19-Year Trajectory of University A-Grade Shares Across COVID-19 and Generative AI Shocks", pad=10)
    axA.grid(axis="y", ls="--", alpha=0.35)
    axA.legend(loc="lower left", ncol=3, frameon=True, facecolor="white", framealpha=0.95, edgecolor="#CCCCCC")

    # --- Panel B ---
    sub3 = t3[t3["model"] == "Model1_GenEd_AGrade_29Ind"].copy()
    label_map_b = {
        "capital": "Capital area (vs non-capital)",
        "private": "Private (vs national/public)",
        "z_log_enrolled": "Log total enrollment (+1 SD)",
        "z_fresh_elite_hs_pct": "Elite HS entrant share (+1 SD)",
        "z_log_exp": "Log per-student exp (+1 SD)",
        "z_merit_scholarship_pct": "Merit scholarship share (+1 SD)",
        "z_fulltime_teaching_pct": "Full-time teaching (+1 SD)",
        "z_small_le20_pct": "Small classes ≤20 (+1 SD)",
        "z_adjunct_hourly_pay_kkrw": "Adjunct hourly pay (+1 SD)",
        "z_sci_papers_per_faculty": "SCI papers/faculty (+1 SD)",
    }
    sub3["label"] = sub3["term"].map(label_map_b)
    sub3 = sub3.dropna(subset=["label"]).sort_values("coef", ascending=True).reset_index(drop=True)

    y_pos = np.arange(len(sub3))
    colors_b = ["#C0392B" if (r["ci_low"] > 0) else ("#1F618D" if r["ci_high"] < 0 else "#7F8C8D")
                for _, r in sub3.iterrows()]
    axB.axvline(0, color="#333333", ls="--", lw=1.1)
    for i, r in sub3.iterrows():
        axB.errorbar(r["coef"], i, xerr=[[r["coef"] - r["ci_low"]], [r["ci_high"] - r["coef"]]],
                     fmt="o", color=colors_b[i], ecolor=colors_b[i], elinewidth=2.0, capsize=3.5, ms=6.0)
    axB.set_yticks(y_pos)
    axB.set_yticklabels(sub3["label"], fontsize=9.2)
    axB.set_xlabel("Adjusted GenEd A-grade difference (pp, 95% CI)")
    axB.set_title("29-Indicator Panel (N = 1,927; Max VIF = 3.59)", pad=10)
    axB.grid(axis="x", ls="--", alpha=0.35)

    # --- Panel C ---
    terms_c = ["capital_area", "rural", "z_exp", "z_ft", "z_small", "z_ba25", "z_fiscal", "z_road_nc"]
    labels_c = {
        "capital_area": "Capital area",
        "rural": "Rural county",
        "z_exp": "Log per-student exp (+1 SD)",
        "z_ft": "Full-time teaching (+1 SD)",
        "z_small": "Small classes ≤20 (+1 SD)",
        "z_ba25": "Adult BA+ 2025 (+1 SD)",
        "z_fiscal": "Fiscal autonomy (+1 SD)",
        "z_road_nc": "Road paving (Neg. Control)",
    }
    models_plot = [
        ("P1_Sens_NonSpatial", "Non-Spatial (Naive)", "#95A5A6", "s", +0.20),
        ("P1_Main_BYM2_RW1_Queen", "BYM2+RW1 (Queen Main)", "#C0392B", "o", 0.0),
        ("P1_Sens_NegControl_Road", "BYM2+RW1 + Neg. Control", "#1B4F72", "^", -0.20),
    ]
    axC.axvline(1.0, color="#333333", ls="--", lw=1.1)
    y_map = {t: i for i, t in enumerate(terms_c[::-1])}
    for m_id, m_lbl, col, mk, dy in models_plot:
        sub = t4[(t4["model"] == m_id) & (t4["term"].isin(terms_c))]
        for _, r in sub.iterrows():
            yy = y_map[r["term"]] + dy
            axC.errorbar(r["est"], yy,
                         xerr=[[r["est"] - r["cri_low"]], [r["cri_high"] - r["est"]]],
                         fmt=mk, color=col, ecolor=col, elinewidth=1.7, capsize=2.8, ms=5.5)
    axC.set_yticks(list(range(len(terms_c))))
    axC.set_yticklabels([labels_c[t] for t in terms_c[::-1]], fontsize=9.2)
    axC.set_xlabel("Posterior Odds Ratio (95% CrI)")
    axC.set_title("R-INLA Spatial Control (ΔWAIC = −697.5)", pad=10)
    axC.grid(axis="x", ls="--", alpha=0.35)
    handles_c = [mlines.Line2D([], [], color=c, marker=mk, ls="-", lw=1.7, ms=5.5, label=lbl)
                 for _, lbl, c, mk, _ in models_plot]
    axC.legend(handles=handles_c, loc="lower right", frameon=True, facecolor="white", framealpha=0.95, edgecolor="#CCCCCC", fontsize=8.4)

    out = os.path.join(P1_DIR, "02_그림", "Fig1_P1_38Semester_GradeInflation_ITS_and_INLA.png")
    fig.savefig(out, dpi=300)
    plt.close(fig)
    print("Saved:", out)


# ==============================================================================
# FIGURE 2: PAPER 2 — Urban-Rural Two Regimes + Interactions + R-INLA Dropout
# ==============================================================================
def build_fig2_p2():
    t1 = pd.read_csv(os.path.join(P2_DIR, "01_결과표", "Table1_P2_UrbanRural_TwoRegimes_Gradient.csv"))
    t2 = pd.read_csv(os.path.join(P2_DIR, "01_결과표", "Table2_P2_SciRep_UrbanRural_Stratified_Models.csv"))
    t4 = pd.read_csv(os.path.join(P2_DIR, "01_결과표", "Table4_P2_INLA_Dropout_FixedEffects.csv"))

    fig = plt.figure(figsize=(19.2, 6.8), dpi=300)
    axA = fig.add_axes([0.052, 0.135, 0.190, 0.690])
    axB = fig.add_axes([0.440, 0.135, 0.205, 0.690])
    axC = fig.add_axes([0.785, 0.135, 0.195, 0.690])

    # Crisp 32pt uniform panel letters right at top-left of each panel column
    fig.text(0.014, 0.960, "A", fontsize=32, fontweight="bold", ha="left", va="top", color="#111111")
    fig.text(0.318, 0.960, "B", fontsize=32, fontweight="bold", ha="left", va="top", color="#111111")
    fig.text(0.672, 0.960, "C", fontsize=32, fontweight="bold", ha="left", va="top", color="#111111")

    # --- Panel A ---
    t1_3 = t1[t1["stratification"] == "Urban-Rural 3-Tier"].set_index("group")
    order3 = ["Metro_Gu", "City_Si", "Rural_Gun"]
    labels3 = ["Metro\nGu", "City\nSi", "Rural\nGun"]
    y_drop = t1_3.loc[order3, "dropout_med"].values
    y_vol  = t1_3.loc[order3, "voluntary_share_med"].values

    x = np.arange(3)
    bars1 = axA.bar(x - 0.18, y_drop, width=0.34, color="#C0392B", alpha=0.88, label="Median dropout rate (%)")
    axA.set_ylabel("Median dropout rate (%)", color="#C0392B", fontweight="bold")
    axA.tick_params(axis="y", labelcolor="#C0392B")
    axA.set_ylim(0, 11.8)
    axA.set_xticks(x)
    axA.set_xticklabels(labels3)
    for b in bars1:
        axA.text(b.get_x() + b.get_width()/2, b.get_height() + 0.22, f"{b.get_height():.2f}%",
                 ha="center", va="bottom", fontsize=9.0, fontweight="bold", color="#922B21")

    axA2 = axA.twinx()
    axA2.spines["top"].set_visible(False)
    bars2 = axA2.bar(x + 0.18, y_vol, width=0.34, color="#1F618D", alpha=0.88, label="Median voluntary share (%)")
    axA2.set_ylabel("Voluntary withdrawal share (%)", color="#1F618D", fontweight="bold")
    axA2.tick_params(axis="y", labelcolor="#1F618D")
    axA2.set_ylim(0, 84)
    for b in bars2:
        axA2.text(b.get_x() + b.get_width()/2, b.get_height() + 1.4, f"{b.get_height():.1f}%",
                  ha="center", va="bottom", fontsize=9.0, fontweight="bold", color="#154360")

    axA.set_title("Opposing Urban–Rural Regimes", pad=10)
    h1, l1 = axA.get_legend_handles_labels()
    h2, l2 = axA2.get_legend_handles_labels()
    axA.legend(h1 + h2, l1 + l2, loc="upper left", frameon=True, facecolor="white", fontsize=8.2)

    # --- Panel B ---
    terms_b = [
        "z_log_exp", "z_dorm_capacity_rate_pct", "z_student_faculty_ratio",
        "z_small_le20_pct", "z_fulltime_teaching_pct", "z_log_schol", "z_fresh_elite_hs_pct"
    ]
    lbl_b = {
        "z_log_exp": "Log per-student exp (+1 SD)",
        "z_dorm_capacity_rate_pct": "Dormitory capacity (+1 SD)",
        "z_student_faculty_ratio": "Student-faculty ratio (+1 SD)",
        "z_small_le20_pct": "Small classes ≤20 (+1 SD)",
        "z_fulltime_teaching_pct": "Full-time teaching (+1 SD)",
        "z_log_schol": "Log scholarship/stu (+1 SD)",
        "z_fresh_elite_hs_pct": "Elite HS share (+1 SD)",
    }
    sub2 = t2[t2["outcome"] == "Overall_Dropout_Rate"].copy()
    sub2_u = sub2[(sub2["stratum"] == "Urban_MetroGu_and_CitySi") & (sub2["term"].isin(terms_b))]
    sub2_r = sub2[(sub2["stratum"] == "Rural_Gun") & (sub2["term"].isin(terms_b))]

    ymap_b = {t: i for i, t in enumerate(terms_b[::-1])}
    axB.axvline(0, color="#333333", ls="--", lw=1.1)
    for _, r in sub2_u.iterrows():
        yy = ymap_b[r["term"]] + 0.16
        axB.errorbar(r["coef"], yy, xerr=[[r["coef"] - r["ci_low"]], [r["ci_high"] - r["coef"]]],
                     fmt="o", color="#2471A3", ecolor="#2471A3", elinewidth=2.0, capsize=3, ms=5.8)
    for _, r in sub2_r.iterrows():
        yy = ymap_b[r["term"]] - 0.16
        axB.errorbar(r["coef"], yy, xerr=[[r["coef"] - r["ci_low"]], [r["ci_high"] - r["coef"]]],
                     fmt="s", color="#D35400", ecolor="#D35400", elinewidth=2.0, capsize=3, ms=5.8)
    axB.set_yticks(list(range(len(terms_b))))
    axB.set_yticklabels([lbl_b[t] for t in terms_b[::-1]], fontsize=9.0)
    axB.set_xlabel("Dropout difference per +1 SD (pp, 95% CI)")
    axB.set_title("Urban vs Rural Stratified Models", pad=10)
    axB.grid(axis="x", ls="--", alpha=0.35)
    axB.legend(handles=[
        mlines.Line2D([], [], color="#2471A3", marker="o", lw=2, ms=5.8, label="Urban (Gu/Si, n=1,694)"),
        mlines.Line2D([], [], color="#D35400", marker="s", lw=2, ms=5.8, label="Rural (Gun, n=177)"),
    ], loc="lower left", frameon=True, facecolor="white", fontsize=8.3)

    # --- Panel C ---
    sub4 = t4[t4["model"] == "P2_Rural_x_Exp_Interaction"].copy()
    order_c = ["rural:z_exp", "z_exp", "z_ft", "z_small", "z_sfr", "rural", "capital_area", "z_fiscal"]
    lbl_c = {
        "rural:z_exp": "Rural × Log Exp (Inter.)",
        "z_exp": "Log per-student exp (+1 SD)",
        "z_ft": "Full-time teaching (+1 SD)",
        "z_small": "Small classes ≤20 (+1 SD)",
        "z_sfr": "Student-faculty ratio (+1 SD)",
        "rural": "Rural county (main)",
        "capital_area": "Capital area",
        "z_fiscal": "Fiscal autonomy (+1 SD)",
    }
    sub4 = sub4[sub4["term"].isin(order_c)].copy()
    ymap_c = {t: i for i, t in enumerate(order_c[::-1])}
    axC.axvline(1.0, color="#333333", ls="--", lw=1.1)
    for _, r in sub4.iterrows():
        yy = ymap_c[r["term"]]
        is_inter = (r["term"] == "rural:z_exp")
        col = "#C0392B" if is_inter else ("#1B4F72" if r["credible"] == "YES" else "#7F8C8D")
        axC.errorbar(r["est"], yy, xerr=[[r["est"] - r["cri_low"]], [r["cri_high"] - r["est"]]],
                     fmt="D" if is_inter else "o", color=col, ecolor=col,
                     elinewidth=2.4 if is_inter else 1.8, capsize=3.2, ms=6.8 if is_inter else 5.5)
    ir = sub4[sub4["term"] == "rural:z_exp"].iloc[0]
    axC.annotate(f"OR = {ir['est']:.3f}\n({ir['cri_low']:.3f}–{ir['cri_high']:.3f})",
                 xy=(ir["est"], ymap_c["rural:z_exp"]),
                 xytext=(1.05, ymap_c["rural:z_exp"] - 0.35),
                 fontsize=8.8, fontweight="bold", color="#C0392B",
                 arrowprops=dict(arrowstyle="->", color="#C0392B", lw=1.2))
    axC.set_yticks(list(range(len(order_c))))
    axC.set_yticklabels([lbl_c[t] for t in order_c[::-1]], fontsize=9.0)
    axC.set_xlim(0.60, 1.52)
    axC.set_xlabel("Posterior Odds Ratio (95% CrI)")
    axC.set_title("R-INLA BYM2+RW1 Dropout (CPO = 0)", pad=10)
    axC.grid(axis="x", ls="--", alpha=0.35)

    out = os.path.join(P2_DIR, "02_그림", "Fig1_P2_Attrition_UrbanRural_TwoRegimes_and_Interactions.png")
    fig.savefig(out, dpi=300)
    plt.close(fig)
    print("Saved:", out)


# ==============================================================================
# FIGURE 3: PAPER 3 — 229-District GIS Choropleths + RW1 Scarring + BYM2 Forest
# ==============================================================================
def build_fig3_p3():
    shp = gpd.read_file(GPKG)
    shp["sig_cd"] = shp["sigungu_cd"].astype(str)
    sup = pd.read_csv(os.path.join(PROC, "13_SUPER_MASTER_전국229시군구_교육학습사회경제_2011_2025.csv"))
    sup["sig_cd"] = sup["sig_cd"].astype(str)

    s19 = sup[(sup["year"] >= 2019) & (sup["year"] <= 2025)].copy()
    s19["paps_low_pct"] = 100.0 * s19["paps_lowfit_n"] / s19["paps_total_n"].replace(0, np.nan)
    agg = s19.groupby("sig_cd", as_index=False).agg(
        paps_low_pct=("paps_low_pct", "mean"),
        afterschool_pct=("afterschool_part_pct", "mean"),
    )
    m_gdf = shp.merge(agg, on="sig_cd", how="left")
    bounds = m_gdf.total_bounds

    p3_fe = pd.read_csv(os.path.join(P3_DIR, "01_결과표", "Table1_P3_INLA_BYM2_All4Outcomes_FixedEffects.csv"))
    rw3   = pd.read_csv(os.path.join(P3_DIR, "01_결과표", "Table3_P3_INLA_RW1_Temporal_PAPS_and_AfterSchool.csv"))

    fig = plt.figure(figsize=(17.2, 13.8), dpi=300)
    # Explicit non-overlapping boxes (zero intrusion of D into C!)
    axA  = fig.add_axes([0.045, 0.515, 0.375, 0.385])
    caxA = fig.add_axes([0.425, 0.575, 0.013, 0.255])
    axB  = fig.add_axes([0.520, 0.515, 0.375, 0.385])
    caxB = fig.add_axes([0.900, 0.575, 0.013, 0.255])
    axC  = fig.add_axes([0.068, 0.075, 0.375, 0.340])
    axD  = fig.add_axes([0.700, 0.075, 0.275, 0.340])

    fig.text(0.018, 0.965, "A", fontsize=32, fontweight="bold", ha="left", va="top", color="#111111")
    fig.text(0.495, 0.965, "B", fontsize=32, fontweight="bold", ha="left", va="top", color="#111111")
    fig.text(0.018, 0.475, "C", fontsize=32, fontweight="bold", ha="left", va="top", color="#111111")
    fig.text(0.495, 0.475, "D", fontsize=32, fontweight="bold", ha="left", va="top", color="#111111")

    # --- Panel A ---
    vmin_a, vmax_a = float(m_gdf["paps_low_pct"].min()), float(m_gdf["paps_low_pct"].max())
    m_gdf.plot(column="paps_low_pct", ax=axA, cmap="YlOrRd", vmin=vmin_a, vmax=vmax_a,
               linewidth=0.25, edgecolor="#555555", missing_kwds={"color": "#D5D8DC"})
    smA = ScalarMappable(norm=Normalize(vmin=vmin_a, vmax=vmax_a), cmap="YlOrRd"); smA._A = []
    cbA = fig.colorbar(smA, cax=caxA); cbA.set_label("PAPS low-fitness grades 4–5 (%)", fontsize=9.6)
    axA.set_axis_off()
    add_north_arrow_and_scalebar(axA, bounds, scale_km=100)
    axA.set_title("Adolescent Low Fitness (21.4M, 2019–2025; φ = 0.907)", pad=10, fontsize=11.4)

    # --- Panel B ---
    vmin_b, vmax_b = float(m_gdf["afterschool_pct"].min()), float(m_gdf["afterschool_pct"].max())
    m_gdf.plot(column="afterschool_pct", ax=axB, cmap="YlGnBu", vmin=vmin_b, vmax=vmax_b,
               linewidth=0.25, edgecolor="#555555", missing_kwds={"color": "#D5D8DC"})
    smB = ScalarMappable(norm=Normalize(vmin=vmin_b, vmax=vmax_b), cmap="YlGnBu"); smB._A = []
    cbB = fig.colorbar(smB, cax=caxB); cbB.set_label("Public after-school participation (%)", fontsize=9.6)
    axB.set_axis_off()
    add_north_arrow_and_scalebar(axB, bounds, scale_km=100)
    axB.set_title("Public After-School Participation (2019–2025; φ = 0.923)", pad=10, fontsize=11.4)

    # --- Panel C ---
    rw_paps = rw3[rw3["model"] == "PAPS_LowFitness_OR"].sort_values("year")
    rw_as   = rw3[rw3["model"] == "AfterSchool_Part_OR"].sort_values("year")

    axC.axhline(1.0, color="#444444", ls="--", lw=1.1)
    axC.axvspan(2019.7, 2021.3, color="#FADBD8", alpha=0.40, label="COVID-19 school closures")
    axC.fill_between(rw_paps["year"], rw_paps["low"], rw_paps["high"], color="#C0392B", alpha=0.18)
    axC.plot(rw_paps["year"], rw_paps["median"], "-o", color="#C0392B", lw=2.4, ms=6.5, label="PAPS low-fitness OR (95% CrI)")
    axC.fill_between(rw_as["year"], rw_as["low"], rw_as["high"], color="#1F618D", alpha=0.16)
    axC.plot(rw_as["year"], rw_as["median"], "-s", color="#1F618D", lw=2.2, ms=6.0, label="After-school participation OR (95% CrI)")

    axC.annotate("2025: OR = 1.12\n(+50% vs 2019,\nno recovery)",
                 xy=(2025, rw_paps.iloc[-1]["median"]),
                 xytext=(2022.0, 1.38),
                 fontsize=9.0, fontweight="bold", color="#922B21",
                 arrowprops=dict(arrowstyle="->", color="#922B21", lw=1.2))
    axC.set_xticks(range(2019, 2026))
    axC.set_ylim(0.50, 1.66)
    axC.set_xlabel("Academic Year (R-INLA RW1 Temporal Random Effect)")
    axC.set_ylabel("Temporal Odds Ratio (95% CrI)")
    axC.set_title("Persistent Post-COVID Fitness Scarring (2019–2025)", pad=10)
    axC.grid(axis="y", ls="--", alpha=0.35)
    axC.legend(loc="lower right", frameon=True, facecolor="white", framealpha=0.95, fontsize=8.4)

    # --- Panel D ---
    picks = [
        ("M3A_PublicLibraryLoans_NB_BYM2", "z_budget",  "M3A Library: Budget (+1 SD)", "#1B4F72"),
        ("M3A_PublicLibraryLoans_NB_BYM2", "z_staff",   "M3A Library: Librarians/100k", "#1B4F72"),
        ("M3A_PublicLibraryLoans_NB_BYM2", "z_ba25",    "M3A Library: Adult BA+ 2025", "#1B4F72"),
        ("M3A_PublicLibraryLoans_NB_BYM2", "z_older",   "M3A Library: Elderly 65+", "#1B4F72"),
        ("M3A_NegControl_Road",            "z_road_nc", "M3A Neg. Control: Road paving", "#7F8C8D"),
        ("M3B_CollegeAdvancement_BB_BYM2", "rural",     "M3B College Adv.: Rural county", "#7D3C98"),
        ("M3B_CollegeAdvancement_BB_BYM2", "z_wage",    "M3B College Adv.: NTS Wage", "#7D3C98"),
        ("M3C_PAPS_LowFitness_21M_BB_BYM2_RW1", "metro_gu", "M3C PAPS Low-Fit: Metro vs Si", "#C0392B"),
        ("M3C_PAPS_LowFitness_21M_BB_BYM2_RW1", "rural",    "M3C PAPS Low-Fit: Rural vs Si", "#C0392B"),
        ("M3C_PAPS_LowFitness_21M_BB_BYM2_RW1", "z_ba25",   "M3C PAPS Low-Fit: Adult BA+", "#C0392B"),
        ("M3D_AfterSchool_Mirror_Beta_BYM2_RW1", "rural",    "M3D After-School: Rural county", "#1E8449"),
        ("M3D_AfterSchool_Mirror_Beta_BYM2_RW1", "z_hagwon", "M3D After-School: Hagwons/1k", "#1E8449"),
    ]
    rows_d = []
    for mod, term, lbl, col in picks:
        m = p3_fe[(p3_fe["model"] == mod) & (p3_fe["term"] == term)]
        if len(m) > 0:
            r = m.iloc[0]
            rows_d.append((lbl, r["est"], r["cri_low"], r["cri_high"], col))
    rows_d = rows_d[::-1]

    axD.axvline(1.0, color="#333333", ls="--", lw=1.1)
    for i, (lbl, est, lo, hi, col) in enumerate(rows_d):
        axD.errorbar(est, i, xerr=[[est - lo], [hi - est]],
                     fmt="o", color=col, ecolor=col, elinewidth=2.0, capsize=3.0, ms=5.8)
    axD.set_yticks(range(len(rows_d)))
    axD.set_yticklabels([r[0] for r in rows_d], fontsize=8.8)
    axD.set_xlabel("Posterior IRR or OR (95% CrI)")
    axD.set_title("BYM2 Structural Drivers Across 4 Outcomes", pad=10)
    axD.grid(axis="x", ls="--", alpha=0.35)

    out = os.path.join(P3_DIR, "02_그림", "Fig1_P3_229District_LearningEquity_GIS_and_RW1.png")
    fig.savefig(out, dpi=300)
    plt.close(fig)
    print("Saved:", out)


if __name__ == "__main__":
    build_fig1_p1()
    build_fig2_p2()
    build_fig3_p3()
    print("ALL 3 MAIN FIGURES (P1, P2, P3) GENERATED.")
