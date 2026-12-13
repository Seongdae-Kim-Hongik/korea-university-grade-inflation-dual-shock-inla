#!/usr/bin/env python3
"""
Generate 300-DPI 3-panel national color GIS maps for Paper 1 and Paper 2 with
EXACT pixel-identical map boxes across Panels A, B, and C, 2x bold uniform panel letters (32pt),
zero title collision, and prominent North arrows.
"""
import os, warnings
warnings.filterwarnings("ignore")
import numpy as np
import pandas as pd
import geopandas as gpd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import BoundaryNorm, ListedColormap, Normalize
from matplotlib.cm import ScalarMappable
from matplotlib.patches import Patch

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 10,
    "axes.titlesize": 11.0,
    "axes.titleweight": "bold",
    "figure.facecolor": "white",
    "axes.facecolor": "white",
})

BASE = os.environ.get("SNU_CTL_BASE", ".")
GPKG = os.environ.get("KOREA_SIGUNGU_GPKG", "data/sigungu_229.gpkg")
GAL  = os.environ.get("FIG_GALLERY_DIR", "outputs/figures_gallery")
os.makedirs(GAL, exist_ok=True)

shp = gpd.read_file(GPKG)
shp["sig_cd"] = shp["sigungu_cd"].astype(str)
bounds = shp.total_bounds

CMAP_EXC = ListedColormap(["#1B4F72", "#5DADE2", "#F4F6F7", "#F5B041", "#B03A2E"])
NORM_EXC = BoundaryNorm([0.0, 0.05, 0.20, 0.80, 0.95, 1.0001], CMAP_EXC.N)

EXC_HANDLES = [
    Patch(facecolor="#B03A2E", edgecolor="#444444", lw=0.4, label="Credible high (P >= 0.95)"),
    Patch(facecolor="#F5B041", edgecolor="#444444", lw=0.4, label="Elevated (0.80 - 0.95)"),
    Patch(facecolor="#F4F6F7", edgecolor="#444444", lw=0.4, label="Neutral (0.20 - 0.80)"),
    Patch(facecolor="#5DADE2", edgecolor="#444444", lw=0.4, label="Reduced (0.05 - 0.20)"),
    Patch(facecolor="#1B4F72", edgecolor="#444444", lw=0.4, label="Credible low (P <= 0.05)"),
    Patch(facecolor="#D5D8DC", edgecolor="#444444", lw=0.4, label="No 4-year university / non-contiguous"),
]

def add_north_scale(ax, b, scale_km=100):
    minx, miny, maxx, maxy = b
    w, h = maxx - minx, maxy - miny
    nx, ny0, ny1 = minx + w * 0.94, miny + h * 0.72, miny + h * 0.89
    ax.annotate("", xy=(nx, ny1), xytext=(nx, ny0),
                arrowprops=dict(arrowstyle="-|>,head_width=0.72,head_length=1.05", lw=3.0, color="#111111"), zorder=10)
    ax.text(nx, ny1 + h * 0.025, "N", ha="center", va="bottom", fontsize=17, fontweight="bold", color="#111111", zorder=10)
    sx0, sy0, sm = minx + w * 0.03, miny + h * 0.04, scale_km * 1000.0
    ax.plot([sx0, sx0 + sm], [sy0, sy0], color="#111111", lw=2.8, solid_capstyle="butt", zorder=10)
    ax.plot([sx0, sx0], [sy0 - h*0.014, sy0 + h*0.014], color="#111111", lw=2.0, zorder=10)
    ax.plot([sx0 + sm, sx0 + sm], [sy0 - h*0.014, sy0 + h*0.014], color="#111111", lw=2.0, zorder=10)
    ax.text(sx0 + sm / 2.0, sy0 + h * 0.022, f"{scale_km} km", ha="center", va="bottom", fontsize=10.2, fontweight="bold", color="#111111", zorder=10)

def build_3panel_gis(df_sub, gdf, spec_a, spec_b, title_c, out_main, out_gal):
    fig = plt.figure(figsize=(19.2, 8.4), dpi=300)
    # EXACT IDENTICAL MAP AXES BOXES (left, bottom, width, height) + generous top header for 32pt letters!
    map_w, map_h, map_y = 0.250, 0.650, 0.145
    axA  = fig.add_axes([0.035, map_y, map_w, map_h])
    caxA = fig.add_axes([0.290, map_y + 0.12, 0.011, 0.42])
    axB  = fig.add_axes([0.375, map_y, map_w, map_h])
    caxB = fig.add_axes([0.630, map_y + 0.12, 0.011, 0.42])
    axC  = fig.add_axes([0.715, map_y, map_w, map_h])

    # Panel letters sitting cleanly ABOVE titles at top-left of each map column (zero collision!)
    fig.text(0.014, 0.965, "A", fontsize=32, fontweight="bold", ha="left", va="top", color="#111111")
    fig.text(0.354, 0.965, "B", fontsize=32, fontweight="bold", ha="left", va="top", color="#111111")
    fig.text(0.694, 0.965, "C", fontsize=32, fontweight="bold", ha="left", va="top", color="#111111")

    for ax, cax, sp in [(axA, caxA, spec_a), (axB, caxB, spec_b)]:
        col, cmap, vmin, vmax, clbl, ttl = sp
        gdf.plot(column=col, ax=ax, cmap=cmap, vmin=vmin, vmax=vmax,
                 linewidth=0.25, edgecolor="#555555", missing_kwds={"color": "#D5D8DC"})
        sm = ScalarMappable(norm=Normalize(vmin=vmin, vmax=vmax), cmap=cmap)
        sm._A = []
        cb = fig.colorbar(sm, cax=cax)
        cb.set_label(clbl, fontsize=9.4)
        cb.ax.tick_params(labelsize=8.8)
        ax.set_axis_off()
        add_north_scale(ax, bounds)
        ax.set_title(ttl, pad=10, fontsize=10.8)

    # Panel C: BYM2 Exceedance Hotspots
    gdf.plot(column="prob_or_gt1", ax=axC, cmap=CMAP_EXC, norm=NORM_EXC,
             linewidth=0.25, edgecolor="#555555", missing_kwds={"color": "#D5D8DC"})
    nh = int((df_sub["prob_or_gt1"] >= 0.95).sum())
    nc = int((df_sub["prob_or_gt1"] <= 0.05).sum())
    axC.set_axis_off()
    add_north_scale(axC, bounds)
    axC.set_title(f"{title_c}\n(Hotspots >=0.95: n={nh}; Coldspots <=0.05: n={nc})", pad=10, fontsize=10.8)

    fig.legend(handles=EXC_HANDLES, loc="lower center", ncol=3, frameon=True,
               facecolor="white", edgecolor="#CCCCCC", fontsize=9.8, bbox_to_anchor=(0.50, 0.016))
    fig.savefig(out_main, dpi=300)
    fig.savefig(out_gal, dpi=300)
    plt.close(fig)
    print("Saved aligned 3-panel GIS:", out_main)

# Paper 1
p1_df = pd.read_csv(f"{BASE}/05_Paper1_GradeInflation_ITS_INLA/01_결과표/TableS5_P1_Spatial_BYM2_101Districts.csv", dtype={"sig_cd": str})
g1 = shp.merge(p1_df, on="sig_cd", how="left")
build_3panel_gis(
    p1_df, g1,
    ("mean_gened_a_2024_25", "YlOrRd", 25, 65, "GenEd A-grade share (%, 2024-2025)",
     "GenAI-Era GenEd A-Grade Share\n(101 University Districts; 2024-2025)"),
    ("gened_a_delta_pp", "RdYlBu_r", -5, 25, "Change vs Pre-COVID 2016-2019 (pp)",
     "Dual-Shock GenEd A-Grade Surge\n(2024-2025 minus 2016-2019, pp)"),
    "BYM2 Spatial Exceedance P(OR > 1)",
    f"{BASE}/05_Paper1_GradeInflation_ITS_INLA/02_그림/Fig3_P1_National_GIS_GradeInflation_and_BYM2.png",
    f"{GAL}/Fig3_P1_National_GIS_GradeInflation_and_BYM2.png",
)

# Paper 2
p2_df = pd.read_csv(f"{BASE}/06_Paper2_Attrition_UrbanRural_INLA/01_결과표/TableS5_P2_Spatial_BYM2_101Districts.csv", dtype={"sig_cd": str})
g2 = shp.merge(p2_df, on="sig_cd", how="left")
build_3panel_gis(
    p2_df, g2,
    ("mean_dropout_pct", "YlOrRd", 2, 11, "10-Year Mean Dropout Rate (%)",
     "University Dropout Rate (2016-2025)\n(101 University Districts; Moran I = 0.244)"),
    ("mean_dropout_2023_25", "OrRd", 2, 13, "Post-COVID Dropout Rate (%, 2023-2025)",
     "Recent Post-COVID Dropout Burden\n(2023-2025 District Mean, %)"),
    "BYM2 Spatial Exceedance P(OR > 1)",
    f"{BASE}/06_Paper2_Attrition_UrbanRural_INLA/02_그림/Fig2_P2_National_GIS_Attrition_and_BYM2.png",
    f"{GAL}/Fig2_P2_National_GIS_Attrition_and_BYM2.png",
)
