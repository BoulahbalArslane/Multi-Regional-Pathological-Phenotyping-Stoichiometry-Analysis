"""
visualization.py
----------------
Publication-grade figure generation module for SEA-AD Quantitative Neuropathology
and Microglial-Amyloid Stoichiometry analyses.

Generates:
1. fig1_regional_at8_wilcoxon_bootstrap.png : Regional pTau (AT8) distributions +
   paired Wilcoxon signed-rank tests with Benjamini-Hochberg FDR & bootstrap 95% CIs.
2. fig2_microglial_amyloid_stoichiometry.png : Regional colocalization fraction of
   6E10 objects with IBA1 + median & 95% bootstrap confidence intervals.
3. fig3_pca_biomarker_phenotyping.png : PCA projection & biomarker loadings on
   log10(x + 1) transformed and StandardScaler-normalized neuropathology metrics.
4. fig4_qnp_ps_regional_trajectories.png : Regional pTau (AT8) progression across
   donor QNP Pseudo-Progression Score (QNP-PS) quartiles.
"""

import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from scipy.stats import wilcoxon
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler


class SEAADVisualizer:
    def __init__(self, stats_engine, output_dir: str = "outputs/figures", dpi: int = 300):
        self.stats = stats_engine
        self.output_dir = output_dir
        self.dpi = dpi
        os.makedirs(self.output_dir, exist_ok=True)
        self._set_style()

    def _set_style(self):
        sns.set_theme(style="ticks", context="notebook")
        plt.rcParams.update({
            "font.size": 10,
            "axes.titlesize": 11.5,
            "axes.titleweight": "bold",
            "axes.labelsize": 10,
            "xtick.labelsize": 9,
            "ytick.labelsize": 9,
            "legend.fontsize": 8.5,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "savefig.bbox": "tight",
        })

    def plot_regional_at8_and_paired_wilcoxon(
        self,
        df: pd.DataFrame,
        reg_order: list | None = None,
        pairs: list | None = None,
        filename: str = "fig1_regional_at8_wilcoxon_bootstrap.png",
    ) -> str:
        if reg_order is None:
            reg_order = ["V1C", "ESOC", "DFC", "MTG", "STG", "MEC", "HIP"]
        if pairs is None:
            pairs = [("HIP", "V1C"), ("MEC", "V1C"), ("HIP", "MTG"), ("MTG", "V1C"), ("DFC", "V1C")]

        sub = df[df["brain region"].isin(reg_order)].copy()
        sub["at8_log1p"] = np.log10(sub["percent AT8 positive area"].clip(lower=0) + 0.01)

        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 5.5), gridspec_kw={"width_ratios": [1.35, 1]})

        palette = sns.color_palette("mako", len(reg_order))
        sns.boxplot(
            data=sub, x="brain region", y="at8_log1p", order=reg_order,
            palette=palette, width=0.55, fliersize=0, ax=ax1
        )
        sns.stripplot(
            data=sub, x="brain region", y="at8_log1p", order=reg_order,
            color="#1f2937", alpha=0.35, size=3.2, jitter=0.18, ax=ax1
        )
        ax1.set_title("A. pTau (AT8) Burden Across Regions")
        ax1.set_xlabel("Brain Region")
        ax1.set_ylabel("log10(AT8 % Positive Area + 0.01)")

        piv = df.pivot(index="Donor ID", columns="brain region", values="percent AT8 positive area")
        labels, med_diffs, ci_lows, ci_highs, raw_p = [], [], [], [], []

        for r1, r2 in pairs:
            if r1 not in piv.columns or r2 not in piv.columns:
                continue
            paired = piv[[r1, r2]].dropna()
            if len(paired) < 5:
                continue
            _, p_val = wilcoxon(paired[r1], paired[r2])
            diffs = (paired[r1] - paired[r2]).values
            obs_diff = float(np.median(diffs))
            boot_diffs = [
                np.median(self.stats.rng.choice(diffs, size=len(diffs), replace=True))
                for _ in range(self.stats.n_bootstrap)
            ]
            c_low, c_high = np.percentile(boot_diffs, [2.5, 97.5])

            labels.append(f"{r1} - {r2} (n={len(paired)})")
            med_diffs.append(obs_diff)
            ci_lows.append(float(c_low))
            ci_highs.append(float(c_high))
            raw_p.append(float(p_val))

        adj_p, _ = self.stats.apply_benjamini_hochberg_fdr(raw_p)
        y_pos = np.arange(len(labels))[::-1]

        ax2.axvline(0, color="#6b7280", linestyle="--", linewidth=1)
        for idx, y in enumerate(y_pos):
            err_low = max(0.0, med_diffs[idx] - ci_lows[idx])
            err_high = max(0.0, ci_highs[idx] - med_diffs[idx])
            ax2.errorbar(
                med_diffs[idx], y, xerr=[[err_low], [err_high]],
                fmt="o", color="#0f766e", ecolor="#0f766e",
                elinewidth=2, capsize=4, markersize=6
            )
            q_label = "q < 0.001" if adj_p[idx] < 0.001 else f"q = {adj_p[idx]:.3f}"
            ax2.text(
                ci_highs[idx] + 0.25, y,
                f"Δ={med_diffs[idx]:.2f} [{q_label}]",
                va="center", fontsize=8.5
            )

        ax2.set_yticks(y_pos)
        ax2.set_yticklabels(labels)
        if ci_lows and ci_highs:
            ax2.set_xlim(min(ci_lows) - 0.5, max(ci_highs) + 3.2)
        ax2.set_xlabel("Paired Median Difference in AT8 % Area (95% Bootstrap CI)")
        ax2.set_title("B. Paired Wilcoxon + Bootstrap CI (BH-FDR)")

        out_path = os.path.join(self.output_dir, filename)
        plt.savefig(out_path, dpi=self.dpi)
        plt.close(fig)
        return out_path

    def plot_microglial_stoichiometry(
        self,
        df: pd.DataFrame,
        regions: list | None = None,
        filename: str = "fig2_microglial_amyloid_stoichiometry.png",
    ) -> str:
        col_pct = "percent of 6e10 positive objects colocalized with Iba1 positive objects"
        work = df.copy()
        work["stoich_fraction"] = work[col_pct] / 100.0

        if regions is None:
            regions = sorted(work["brain region"].dropna().unique().tolist())

        sub = work[work["brain region"].isin(regions)].copy()
        stats_rows = []
        for r in regions:
            vals = sub.loc[sub["brain region"] == r, "stoich_fraction"].dropna().values
            if len(vals) == 0:
                continue
            med = float(np.median(vals))
            lo, hi = self.stats.bootstrap_median_ci(vals)
            stats_rows.append((r, med, lo, hi))

        stats_rows.sort(key=lambda item: item[1])
        ordered_regions = [item[0] for item in stats_rows]

        fig, ax = plt.subplots(figsize=(11.5, 5.2))
        sns.boxplot(
            data=sub, x="brain region", y="stoich_fraction",
            order=ordered_regions, palette="crest", width=0.52, fliersize=2, ax=ax
        )
        for i, (_, med, lo, hi) in enumerate(stats_rows):
            ax.errorbar(
                i, med,
                yerr=[[max(0.0, med - lo)], [max(0.0, hi - med)]],
                fmt="D", color="#b91c1c", ecolor="#b91c1c",
                elinewidth=1.8, capsize=3, markersize=5,
                label="Median & 95% Bootstrap CI" if i == 0 else ""
            )

        ax.set_title("Microglial-Amyloid Colocalization Fraction Across Regions")
        ax.set_xlabel("Brain Region (Ordered by Median Fraction)")
