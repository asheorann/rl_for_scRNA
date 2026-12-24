#!/usr/bin/env python3
"""
Compute reference values for Task B from real GSE166321 expression data.
Explicit estimand definition and scipy-based Welch statistics.
"""

import numpy as np
import scanpy as sc
from scipy import stats
import json
import warnings
warnings.filterwarnings("ignore")

def main():
    print("=" * 70)
    print("PHASE 1: REFERENCE VALUE COMPUTATION FROM REAL EXPRESSION DATA")
    print("=" * 70)

    # Load data
    adata = sc.read_h5ad("data/processed/GSE166321_annotated_simple.h5ad")

    # Filter to EPC and EP
    mask = adata.obs["treatment"].isin(["EPC", "EP"])
    adata_filtered = adata[mask].copy()

    print(f"\nDataset: {adata_filtered.shape[0]} cells x {adata_filtered.shape[1]} genes")
    print("Treatments: EPC vs EP (8 independent mice)")

    # ESTIMAND DEFINITION
    print("\n" + "=" * 70)
    print("ESTIMAND DEFINITION")
    print("=" * 70)
    print("""
Expression measure: Mean log1p-normalized expression
  - Data in adata.X is log1p(counts/total * 10000) normalized
  - For each gene, compute per-mouse mean: mean of cell-level values
  - This is NOT pseudobulk (which aggregates raw counts first)
  - Biological unit: mouse (n=4 per group)
  - Statistical test: Welch two-sample t-test (unequal variance)
""")

    # Target genes
    genes = ["Dynll1", "Trf", "Slpi"]
    mice_epc = ["EPC_1", "EPC_2", "EPC_3", "EPC_4"]
    mice_ep = ["EP_1", "EP_2", "EP_3", "EP_4"]

    # Check genes exist
    print("Checking gene availability:")
    for gene in genes:
        if gene in adata_filtered.var_names:
            print(f"  {gene}: FOUND")
        else:
            print(f"  {gene}: NOT FOUND")

    def compute_per_mouse_means(adata, gene):
        """Compute mean log1p-normalized expression per mouse."""
        gene_idx = np.where(adata.var_names == gene)[0][0]

        per_mouse = {}
        for mouse in mice_epc + mice_ep:
            mask = (adata.obs["mouse_id"] == mouse).values  # Convert to numpy array
            values = adata.X[mask, gene_idx]
            if hasattr(values, "toarray"):
                values = values.toarray().flatten()
            else:
                values = np.array(values).flatten()
            per_mouse[mouse] = float(np.mean(values))

        return per_mouse

    def welch_analysis(epc_vals, ep_vals):
        """Full Welch t-test analysis with scipy."""
        epc = np.array(epc_vals)
        ep = np.array(ep_vals)

        # Welch t-test
        t_stat, p_value = stats.ttest_ind(epc, ep, equal_var=False)

        # Group statistics
        epc_mean = np.mean(epc)
        ep_mean = np.mean(ep)
        epc_sd = np.std(epc, ddof=1)
        ep_sd = np.std(ep, ddof=1)

        # Confidence interval for difference
        diff = epc_mean - ep_mean
        se = np.sqrt(epc_sd**2/len(epc) + ep_sd**2/len(ep))

        # Welch-Satterthwaite df
        num = (epc_sd**2/len(epc) + ep_sd**2/len(ep))**2
        denom = (epc_sd**2/len(epc))**2/(len(epc)-1) + (ep_sd**2/len(ep))**2/(len(ep)-1)
        df = num / denom

        # 95% CI
        t_crit = stats.t.ppf(0.975, df)
        ci_low = diff - t_crit * se
        ci_high = diff + t_crit * se

        return {
            "t_stat": float(t_stat),
            "p_value": float(p_value),
            "df": float(df),
            "epc_mean": float(epc_mean),
            "ep_mean": float(ep_mean),
            "epc_sd": float(epc_sd),
            "ep_sd": float(ep_sd),
            "diff": float(diff),
            "ci_95_low": float(ci_low),
            "ci_95_high": float(ci_high),
            "se": float(se)
        }

    # Compute for each gene
    print("\n" + "=" * 70)
    print("GENE-BY-GENE ANALYSIS")
    print("=" * 70)

    results = {}
    for gene in genes:
        print(f"\n{'='*20} {gene} {'='*20}")

        per_mouse = compute_per_mouse_means(adata_filtered, gene)

        epc_vals = [per_mouse[m] for m in mice_epc]
        ep_vals = [per_mouse[m] for m in mice_ep]

        analysis = welch_analysis(epc_vals, ep_vals)
        results[gene] = {"per_mouse": per_mouse, "analysis": analysis}

        print("\nPer-mouse mean expression (log1p normalized):")
        epc_str = ", ".join([f"{v:.4f}" for v in epc_vals])
        ep_str = ", ".join([f"{v:.4f}" for v in ep_vals])
        print(f"  EPC: [{epc_str}]")
        print(f"  EP:  [{ep_str}]")

        print("\nGroup statistics:")
        print(f"  EPC mean: {analysis['epc_mean']:.4f} (SD: {analysis['epc_sd']:.4f})")
        print(f"  EP mean:  {analysis['ep_mean']:.4f} (SD: {analysis['ep_sd']:.4f})")

        print("\nWelch t-test:")
        print(f"  t = {analysis['t_stat']:.4f}")
        print(f"  df = {analysis['df']:.2f}")
        print(f"  p = {analysis['p_value']:.6f}")
        print(f"  diff = {analysis['diff']:.4f}")
        print(f"  95% CI: [{analysis['ci_95_low']:.4f}, {analysis['ci_95_high']:.4f}]")

        # Classification
        if analysis["p_value"] < 0.05:
            classification = "SUPPORTED (p < 0.05)"
        elif analysis["p_value"] < 0.10:
            classification = "BORDERLINE (0.05 <= p < 0.10)"
        else:
            classification = "NOT SUPPORTED (p >= 0.10)"
        print(f"\nClassification: {classification}")

    print("\n" + "=" * 70)
    print("BATCH-SPECIFIC ANALYSIS")
    print("=" * 70)

    for gene in genes:
        print(f"\n--- {gene} batch patterns ---")
        per_mouse = results[gene]["per_mouse"]

        # Batch A: EPC_1, EPC_2 vs EP_1, EP_2
        batch_a_epc = [per_mouse["EPC_1"], per_mouse["EPC_2"]]
        batch_a_ep = [per_mouse["EP_1"], per_mouse["EP_2"]]
        batch_a_diff = np.mean(batch_a_epc) - np.mean(batch_a_ep)

        # Batch B: EPC_3, EPC_4 vs EP_3, EP_4
        batch_b_epc = [per_mouse["EPC_3"], per_mouse["EPC_4"]]
        batch_b_ep = [per_mouse["EP_3"], per_mouse["EP_4"]]
        batch_b_diff = np.mean(batch_b_epc) - np.mean(batch_b_ep)

        print(f"  Batch A diff: {batch_a_diff:+.4f}")
        print(f"  Batch B diff: {batch_b_diff:+.4f}")

        if np.sign(batch_a_diff) != np.sign(batch_b_diff):
            print("  WARNING: Sign flip between batches!")
        elif abs(batch_a_diff - batch_b_diff) > 0.1:
            print(f"  Note: Substantial batch variation ({abs(batch_a_diff - batch_b_diff):.4f})")
        else:
            print("  Batch effects consistent")

    print("\n" + "=" * 70)
    print("LEAVE-ONE-OUT SENSITIVITY")
    print("=" * 70)

    for gene in genes:
        print(f"\n--- {gene} LOO sensitivity ---")
        per_mouse = results[gene]["per_mouse"]

        epc_vals = [per_mouse[m] for m in mice_epc]
        ep_vals = [per_mouse[m] for m in mice_ep]

        full_diff = np.mean(epc_vals) - np.mean(ep_vals)

        for i, mouse in enumerate(mice_epc):
            loo_epc = [v for j, v in enumerate(epc_vals) if j != i]
            loo_diff = np.mean(loo_epc) - np.mean(ep_vals)
            change = loo_diff - full_diff
            _, loo_p = stats.ttest_ind(loo_epc, ep_vals, equal_var=False)
            print(f"  Without {mouse}: diff={loo_diff:+.4f} (change: {change:+.4f}), p={loo_p:.4f}")

    print("\n" + "=" * 70)
    print("SUMMARY: RECOMMENDED CLASSIFICATIONS")
    print("=" * 70)

    for gene in genes:
        analysis = results[gene]["analysis"]
        p = analysis["p_value"]
        t = analysis["t_stat"]

        if p < 0.01:
            status = "validated"
            reason = f"Strong statistical support (t={t:.2f}, p={p:.4f})"
        elif p < 0.05:
            status = "validated"
            reason = f"Statistical support (t={t:.2f}, p={p:.4f})"
        elif p < 0.10:
            status = "inconclusive"
            reason = f"Borderline significance (t={t:.2f}, p={p:.4f})"
        else:
            status = "not_robust"
            reason = f"Not statistically supported (t={t:.2f}, p={p:.4f})"

        print(f"\n{gene}: {status.upper()}")
        print(f"  {reason}")

    # Output JSON for grader
    print("\n" + "=" * 70)
    print("JSON OUTPUT FOR expected.json")
    print("=" * 70)

    output = {}
    for gene in genes:
        pm = results[gene]["per_mouse"]
        an = results[gene]["analysis"]
        output[gene] = {
            "epc_per_mouse": {m: round(pm[m], 4) for m in mice_epc},
            "ep_per_mouse": {m: round(pm[m], 4) for m in mice_ep},
            "epc_mean": round(an["epc_mean"], 4),
            "ep_mean": round(an["ep_mean"], 4),
            "epc_sd": round(an["epc_sd"], 4),
            "ep_sd": round(an["ep_sd"], 4),
            "t_statistic": round(an["t_stat"], 2),
            "p_value": round(an["p_value"], 4),
            "df": round(an["df"], 2)
        }

    print(json.dumps(output, indent=2))


if __name__ == "__main__":
    main()
