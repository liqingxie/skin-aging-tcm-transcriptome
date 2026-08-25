"""Python-only supplementary plot for the preregistered Phase 05 secondary analysis."""
from pathlib import Path
import pandas as pd
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(r"<PROJECT_ROOT>")
OUT = ROOT / "103_PXD029785_external_proteomics_audit" / "05_secondary_cross_omic_program_concordance"

mpl.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "font.size": 7, "axes.linewidth": 0.8, "axes.spines.top": False, "axes.spines.right": False,
    "svg.fonttype": "none", "pdf.fonttype": 42,
})

sign = pd.read_csv(OUT / "PROGRAM_SIGN_CONCORDANCE_RESULTS.csv")
gene = pd.read_csv(OUT / "SECONDARY_CROSS_OMIC_GENE_LEVEL_RESULTS.csv")
cor = pd.read_csv(OUT / "PROGRAM_EFFECT_RANK_CORRELATION_RESULTS.csv")

labels = {
    "translation": "Translation",
    "macroautophagy": "Macroautophagy",
    "mTORC1": "mTORC1",
    "PI3K_AKT_mTOR": "PI3K–AKT–mTOR",
    "robust_transcriptomic_candidates": "Robust candidates†",
}
colors = {"translation": "#276FBF", "macroautophagy": "#4E9F7C", "mTORC1": "#B87333", "PI3K_AKT_mTOR": "#7B6DAD", "robust_transcriptomic_candidates": "#777777"}
ordered = list(labels)
sign["display"] = sign["analysis_set"].map(labels)
sign = sign.set_index("analysis_set").loc[ordered].reset_index()

fig = plt.figure(figsize=(7.2, 3.15), constrained_layout=True)
grid = fig.add_gridspec(1, 2, width_ratios=[1.05, 1.35])

# A: frozen set-level sign-concordance result.
ax = fig.add_subplot(grid[0, 0])
y = list(range(len(sign)))[::-1]
for yy, row in zip(y, sign.to_dict("records")):
    prop = row["prop_concordant"] * 100
    lo = row["prop_wilson_ci_low"] * 100
    hi = row["prop_wilson_ci_high"] * 100
    ax.errorbar(prop, yy, xerr=[[prop-lo], [hi-prop]], fmt="o", ms=5.2, lw=1.2,
                color=colors[row["analysis_set"]], capsize=2, zorder=3)
    q = row["permutation_BH_q"]
    ptxt = f"q={q:.4f}" if pd.notna(q) else f"P={row['permutation_one_sided_p']:.4f}‡"
    ax.text(83.5, yy, ptxt, va="center", ha="left", fontsize=6)
ax.axvline(52.80, color="#666666", ls="--", lw=0.9, zorder=1)
ax.text(52.8, len(sign)-0.15, "Full-universe background: 52.80%", ha="center", va="bottom", fontsize=6, color="#555555")
ax.set(yticks=y, yticklabels=sign["display"], xlim=(40, 100), xlabel="Direction-concordant gene–protein pairs (%)", title="a  Prespecified program-level sign concordance")
ax.tick_params(axis="y", length=0)

# B: all strict unique pairs; density prevents overplotting.
ax = fig.add_subplot(grid[0, 1])
hb = ax.hexbin(gene["beta_per_10_years"], gene["AgeBeta"], gridsize=55, mincnt=1,
               cmap="Blues", linewidths=0, rasterized=True)
ax.axhline(0, color="#777777", lw=0.7, zorder=0)
ax.axvline(0, color="#777777", lw=0.7, zorder=0)
all_spearman = cor[(cor.analysis_set == "ALL_UNIQUE_MAPPINGS") & (cor.correlation == "spearman")].iloc[0]
ax.text(0.02, 0.98, f"n = 8,938\nSpearman ρ = {all_spearman.rho_or_r:.3f}\nDescriptive bootstrap 95% CI\n[{all_spearman.bootstrap95_low:.3f}, {all_spearman.bootstrap95_high:.3f}]",
        transform=ax.transAxes, ha="left", va="top", fontsize=6.2,
        bbox=dict(boxstyle="round,pad=0.25", facecolor="white", edgecolor="#bdbdbd", linewidth=0.6))
ax.set(xlabel="Frozen RNA age coefficient per 10 years", ylabel="Published protein AgeBeta", title="b  Rank-based RNA–protein effect concordance")
cbar = fig.colorbar(hb, ax=ax, pad=0.02, fraction=0.045)
cbar.set_label("Pairs per hexagon", fontsize=6)
cbar.ax.tick_params(labelsize=6)

fig.text(0.5, -0.02, "Secondary analysis of a shared 82-donor GESTALT cohort; same-sign proportions are not independent replication rates. †Selection-conditioned descriptive set. ‡Not included in the four-program BH family.",
         ha="center", va="top", fontsize=6)

prefix = OUT / "Supplementary_Figure_Phase05_Secondary_Program_Concordance"
fig.savefig(f"{prefix}.pdf", bbox_inches="tight")
fig.savefig(f"{prefix}.svg", bbox_inches="tight")
fig.savefig(f"{prefix}.png", dpi=300, bbox_inches="tight")

source = sign[["analysis_set", "display", "n_set", "n_concordant", "prop_concordant", "prop_wilson_ci_low", "prop_wilson_ci_high", "permutation_one_sided_p", "permutation_BH_q"]].copy()
source.to_csv(OUT / "Supplementary_Figure_Phase05_SourceData_PanelA.csv", index=False)
gene[["gene_symbol", "beta_per_10_years", "AgeBeta", "direction_relation", "evidence_class"]].to_csv(OUT / "Supplementary_Figure_Phase05_SourceData_PanelB.csv", index=False)
