"""
stats.py
--------
Non-parametric statistical inference engine:
- Bootstrap 95% Confidence Intervals & Median Differences
- Wilcoxon Signed-Rank Tests (Paired regional comparisons)
- Benjamini-Hochberg False Discovery Rate (FDR) correction
"""

import numpy as np
import pandas as pd
from scipy.stats import wilcoxon, mannwhitneyu

class NonParametricStatsEngine:
    def __init__(self, n_bootstrap: int = 10000, random_state: int = 42):
        self.n_bootstrap = n_bootstrap
        self.rng = np.random.default_rng(random_state)

    def bootstrap_median_ci(self, data: np.ndarray, alpha: float = 0.05) -> tuple:
        """
        Computes the bootstrap 95% confidence interval for the median of a 1D array.
        """
        clean_data = data[~np.isnan(data)]
        if len(clean_data) == 0:
            return np.nan, np.nan
        
        boot_medians = []
        for _ in range(self.n_bootstrap):
            sample = self.rng.choice(clean_data, size=len(clean_data), replace=True)
            boot_medians.append(np.median(sample))
            
        lower_percentile = (alpha / 2) * 100
        upper_percentile = (1 - alpha / 2) * 100
        ci_lower = np.percentile(boot_medians, lower_percentile)
        ci_upper = np.percentile(boot_medians, upper_percentile)
        
        return ci_lower, ci_upper

    def bootstrap_median_difference(self, group_a: np.ndarray, group_b: np.ndarray, alpha: float = 0.05) -> dict:
        """
        Computes the bootstrap median difference (group_a - group_b) along with 
        its 95% confidence interval.
        """
        a = group_a[~np.isnan(group_a)]
        b = group_b[~np.isnan(group_b)]
        
        if len(a) == 0 or len(b) == 0:
            return {"observed_diff": np.nan, "ci_lower": np.nan, "ci_upper": np.nan}
            
        obs_diff = np.median(a) - np.median(b)
        boot_diffs = []
        
        for _ in range(self.n_bootstrap):
            sample_a = self.rng.choice(a, size=len(a), replace=True)
            sample_b = self.rng.choice(b, size=len(b), replace=True)
            boot_diffs.append(np.median(sample_a) - np.median(sample_b))
            
        ci_lower = np.percentile(boot_diffs, (alpha / 2) * 100)
        ci_upper = np.percentile(boot_diffs, (1 - alpha / 2) * 100)
        
        return {
            "observed_diff": obs_diff,
            "ci_lower": ci_lower,
            "ci_upper": ci_upper
        }

    def paired_wilcoxon_test(self, df: pd.DataFrame, donor_col: str, region_col: str, 
                             value_col: str, region_a: str, region_b: str) -> dict:
        """
        Performs a paired Wilcoxon signed-rank test between two brain regions 
        for a specific biomarker using matched donors.
        """
        pivoted = df.pivot(index=donor_col, columns=region_col, values=value_col)
        if region_a not in pivoted.columns or region_b not in pivoted.columns:
            return {"statistic": np.nan, "p_value": np.nan, "n_pairs": 0}
            
        paired_subset = pivoted[[region_a, region_b]].dropna()
        if len(paired_subset) < 5:
            return {"statistic": np.nan, "p_value": np.nan, "n_pairs": len(paired_subset)}
            
        x = paired_subset[region_a].values
        y = paired_subset[region_b].values
        
        try:
            stat, p_val = wilcoxon(x, y)
        except ValueError:
            # Occurs if all differences are zero
            stat, p_val = 0.0, 1.0
            
        return {
            "statistic": stat,
            "p_value": p_val,
            "n_pairs": len(paired_subset)
        }

    def apply_benjamini_hochberg_fdr(self, p_values: list, alpha: float = 0.05) -> tuple:
        """
        Applies Benjamini-Hochberg False Discovery Rate (FDR) correction 
        to a list of p-values.
        """
        p_arr = np.array(p_values)
        n = len(p_arr)
        if n == 0:
            return np.array([]), np.array([])
            
        sorted_indices = np.argsort(p_arr)
        sorted_p = p_arr[sorted_indices]
        
        adjusted_p = np.empty(n)
        prev = 1.0
        
        for i in range(n - 1, -1, -1):
            rank = i + 1
            val = (n / rank) * sorted_p[i]
            prev = min(prev, val)
            adjusted_p[sorted_indices[i]] = min(1.0, prev)
            
        significant = adjusted_p <= alpha
        return adjusted_p, significant


if __name__ == "__main__":
    # Quick sanity check test with synthetic paired data
    np.random.seed(42)
    dummy_df = pd.DataFrame({
        'Donor': [f'D{i}' for i in range(20)] * 2,
        'Region': ['MTG']*20 + ['DFC']*20,
        'pTau_load': np.concatenate([np.random.exponential(2, 20), np.random.exponential(5, 20)])
    })
    
    engine = NonParametricStatsEngine(n_bootstrap=1000)
    res = engine.paired_wilcoxon_test(dummy_df, 'Donor', 'Region', 'pTau_load', 'MTG', 'DFC')
    print("Test Paired Wilcoxon Result:", res)
