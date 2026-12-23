#!/usr/bin/env python3
"""
GSE166321 Data Ingestion Audit
==============================
Verifies that the ingestion pipeline preserved all original data without
modification. Checks for:
- Count matrix integrity (no filtering, normalization, scaling, imputation)
- Cell barcode preservation and ordering
- Gene identifier preservation and ordering
- Barcode-to-mouse mapping accuracy
- Metadata alignment

Uses memory-efficient methods - never densifies the full matrix.
"""

import gzip
import hashlib
import json
from pathlib import Path
from datetime import datetime
from typing import Dict, List, Tuple, Any

import numpy as np
import pandas as pd
import scipy.sparse as sp
import scipy.io as sio
import anndata as ad

# =============================================================================
# Audit Configuration
# =============================================================================

PROJECT_DIR = Path(__file__).parent.parent
DATA_DIR = PROJECT_DIR / "data"
RAW_DIR = DATA_DIR / "raw"
PROCESSED_DIR = DATA_DIR / "processed"

ORIGINAL_FILES = {
    "matrix": RAW_DIR / "GSE166321_aggrmatrix.mtx.gz",
    "barcodes": RAW_DIR / "GSE166321_aggrbarcodes.tsv.gz",
    "features": RAW_DIR / "GSE166321_aggrfeatures.tsv.gz",
}

PROCESSED_FILE = PROCESSED_DIR / "GSE166321_raw.h5ad"

# Expected barcode-to-sample mapping from authors' code
# Source: https://github.com/Dimitri-Sid/Entinostat_ICI_scRNAseq/blob/main/2_create_monocle3CDS.r
EXPECTED_SAMPLE_ORDER = [
    "AE3DGELIB",      # suffix -1
    "AEC13DGELIB",    # suffix -2
    "AEC23DGELIB",    # suffix -3
    "AEP13DGELIB",    # suffix -4
    "AEP23DGELIB",    # suffix -5
    "AEPC13DGELIB",   # suffix -6
    "AEPC23DGELIB",   # suffix -7
    "AV3DGELIB",      # suffix -8
    "BE3DGELIB",      # suffix -9
    "BEC13DGELIB",    # suffix -10
    "BEC23DGELIB",    # suffix -11
    "BEP13DGELIB",    # suffix -12
    "BEP23DGELIB",    # suffix -13
    "BEPC13DGELIB",   # suffix -14
    "BEPC23DGELIB",   # suffix -15
    "BV3DGELIB",      # suffix -16
]

EXPECTED_TREATMENT_MAP = {
    "AV3DGELIB": "V", "BV3DGELIB": "V",
    "AE3DGELIB": "E", "BE3DGELIB": "E",
    "AEC13DGELIB": "EC", "AEC23DGELIB": "EC", "BEC13DGELIB": "EC", "BEC23DGELIB": "EC",
    "AEP13DGELIB": "EP", "AEP23DGELIB": "EP", "BEP13DGELIB": "EP", "BEP23DGELIB": "EP",
    "AEPC13DGELIB": "EPC", "AEPC23DGELIB": "EPC", "BEPC13DGELIB": "EPC", "BEPC23DGELIB": "EPC",
}


def compute_file_hash(filepath: Path) -> str:
    """Compute MD5 hash of a file."""
    md5 = hashlib.md5()
    with open(filepath, 'rb') as f:
        for chunk in iter(lambda: f.read(8192), b''):
            md5.update(chunk)
    return md5.hexdigest()


def load_original_barcodes() -> pd.Series:
    """Load barcodes from original GEO file."""
    df = pd.read_csv(ORIGINAL_FILES["barcodes"], sep='\t', header=None, compression='gzip')
    return df.iloc[:, 0]


def load_original_features() -> pd.DataFrame:
    """Load features from original GEO file."""
    df = pd.read_csv(ORIGINAL_FILES["features"], sep='\t', header=None, compression='gzip')
    return df


def load_mtx_header() -> Tuple[int, int, int]:
    """Load just the MTX header without reading data."""
    with gzip.open(ORIGINAL_FILES["matrix"], 'rt') as f:
        line = f.readline()
        while line.startswith('%'):
            line = f.readline()
        dims = line.strip().split()
        return int(dims[0]), int(dims[1]), int(dims[2])  # n_genes, n_cells, nnz


def sample_mtx_values(n_samples: int = 1000) -> List[Tuple[int, int, float]]:
    """Sample values from the original MTX file for spot-checking."""
    samples = []
    with gzip.open(ORIGINAL_FILES["matrix"], 'rt') as f:
        # Skip header
        line = f.readline()
        while line.startswith('%'):
            line = f.readline()
        # Skip dimensions line
        dims = line.strip().split()
        total_entries = int(dims[2])

        # Determine which lines to sample (evenly distributed)
        sample_indices = set(np.linspace(0, total_entries-1, n_samples, dtype=int))

        for i, line in enumerate(f):
            if i in sample_indices:
                parts = line.strip().split()
                row = int(parts[0]) - 1  # Convert to 0-indexed
                col = int(parts[1]) - 1
                val = float(parts[2])
                samples.append((row, col, val))
            if i > max(sample_indices):
                break

    return samples


def verify_matrix_properties(adata: ad.AnnData) -> Dict[str, Any]:
    """Verify matrix properties without densifying."""
    results = {
        "sparse_format": type(adata.X).__name__,
        "is_sparse": sp.issparse(adata.X),
        "dtype": str(adata.X.dtype),
    }

    # Check for signs of normalization/scaling
    # Sample some values to check if they look like raw counts
    if sp.issparse(adata.X):
        # Get a sample of non-zero values
        coo = adata.X.tocoo()
        sample_size = min(10000, len(coo.data))
        sample_indices = np.random.choice(len(coo.data), sample_size, replace=False)
        sample_values = coo.data[sample_indices]

        results["sample_min"] = float(sample_values.min())
        results["sample_max"] = float(sample_values.max())
        results["sample_mean"] = float(sample_values.mean())

        # Check if values are integers (raw counts)
        is_integer = np.allclose(sample_values, np.round(sample_values))
        results["values_are_integers"] = bool(is_integer)

        # Check for negative values (would indicate scaling)
        results["has_negative_values"] = bool((sample_values < 0).any())

        # Check if values seem normalized (would have values mostly < 10)
        results["likely_normalized"] = bool(sample_values.max() < 100 and sample_values.mean() < 1)

    return results


def verify_count_integrity(adata: ad.AnnData, n_samples: int = 1000) -> Dict[str, Any]:
    """Verify that counts in AnnData match original MTX file."""
    results = {
        "verification_type": "spot_check",
        "n_samples": n_samples,
        "matches": 0,
        "mismatches": 0,
        "mismatch_details": [],
    }

    # Sample values from original MTX
    original_samples = sample_mtx_values(n_samples)

    # The MTX is genes x cells, AnnData is cells x genes
    # So MTX[gene, cell] = AnnData[cell, gene]
    for gene_idx, cell_idx, original_val in original_samples:
        # Access single element from sparse matrix efficiently
        adata_val = adata.X[cell_idx, gene_idx]
        if sp.issparse(adata.X):
            adata_val = adata_val.toarray()[0, 0] if hasattr(adata_val, 'toarray') else float(adata_val)

        if np.isclose(original_val, adata_val):
            results["matches"] += 1
        else:
            results["mismatches"] += 1
            if len(results["mismatch_details"]) < 10:  # Keep first 10 mismatches
                results["mismatch_details"].append({
                    "gene_idx": gene_idx,
                    "cell_idx": cell_idx,
                    "original": original_val,
                    "adata": float(adata_val),
                })

    results["match_rate"] = results["matches"] / n_samples
    results["all_matched"] = results["mismatches"] == 0

    return results


def verify_dimensions(adata: ad.AnnData) -> Dict[str, Any]:
    """Verify matrix dimensions match original."""
    orig_n_genes, orig_n_cells, orig_nnz = load_mtx_header()

    results = {
        "original_genes": orig_n_genes,
        "original_cells": orig_n_cells,
        "original_nnz": orig_nnz,
        "adata_cells": adata.n_obs,
        "adata_genes": adata.n_vars,
        "adata_nnz": adata.X.nnz if sp.issparse(adata.X) else (adata.X != 0).sum(),
        "verification_type": "exact",
    }

    results["cells_match"] = orig_n_cells == adata.n_obs
    results["genes_match"] = orig_n_genes == adata.n_vars
    results["nnz_match"] = orig_nnz == results["adata_nnz"]
    results["all_dimensions_match"] = all([
        results["cells_match"],
        results["genes_match"],
        results["nnz_match"],
    ])

    return results


def verify_barcodes(adata: ad.AnnData) -> Dict[str, Any]:
    """Verify cell barcodes match original file exactly."""
    original_barcodes = load_original_barcodes()
    adata_barcodes = pd.Series(adata.obs_names)

    results = {
        "verification_type": "exact",
        "original_count": len(original_barcodes),
        "adata_count": len(adata_barcodes),
        "count_match": len(original_barcodes) == len(adata_barcodes),
    }

    if results["count_match"]:
        # Check exact match in order
        exact_match = (original_barcodes.values == adata_barcodes.values).all()
        results["exact_order_match"] = bool(exact_match)

        # Check set equality (same barcodes, possibly different order)
        set_match = set(original_barcodes) == set(adata_barcodes)
        results["set_match"] = set_match

        # Find any differences
        if not exact_match:
            diff_indices = np.where(original_barcodes.values != adata_barcodes.values)[0]
            results["n_differences"] = len(diff_indices)
            results["first_diff_index"] = int(diff_indices[0]) if len(diff_indices) > 0 else None
    else:
        results["exact_order_match"] = False
        results["set_match"] = False

    return results


def verify_features(adata: ad.AnnData) -> Dict[str, Any]:
    """Verify gene identifiers match original file."""
    original_features = load_original_features()

    # Original has: gene_id (Ensembl), gene_symbol, feature_type
    orig_gene_ids = original_features.iloc[:, 0].values
    orig_gene_symbols = original_features.iloc[:, 1].values

    results = {
        "verification_type": "exact",
        "original_count": len(original_features),
        "adata_count": adata.n_vars,
        "count_match": len(original_features) == adata.n_vars,
    }

    if results["count_match"]:
        # Check gene symbols (used as var_names)
        # Note: duplicates were made unique with suffix
        adata_symbols = adata.var_names.values

        # Count how many match exactly
        exact_matches = sum(1 for a, b in zip(orig_gene_symbols, adata_symbols) if a == b)
        results["exact_symbol_matches"] = exact_matches
        results["symbol_match_rate"] = exact_matches / len(orig_gene_symbols)

        # Check if differences are only due to duplicate handling
        non_matches = [(i, orig_gene_symbols[i], adata_symbols[i])
                       for i in range(len(orig_gene_symbols))
                       if orig_gene_symbols[i] != adata_symbols[i]]

        # Duplicates would have suffixes like "-1", "-2"
        duplicate_handled = all(
            adata_sym.startswith(orig_sym) and adata_sym[len(orig_sym):].startswith('-')
            for _, orig_sym, adata_sym in non_matches
        )
        results["differences_are_duplicate_handling"] = duplicate_handled
        results["n_duplicates_handled"] = len(non_matches)

        # Check Ensembl IDs in var
        if 'gene_id' in adata.var.columns:
            adata_gene_ids = adata.var['gene_id'].values
            gene_id_match = (orig_gene_ids == adata_gene_ids).all()
            results["gene_ids_match"] = bool(gene_id_match)
        else:
            results["gene_ids_match"] = "gene_id column not found"

    return results


def verify_barcode_mapping(adata: ad.AnnData) -> Dict[str, Any]:
    """Verify barcode-to-sample mapping against authors' code."""
    results = {
        "verification_type": "exact",
        "issues": [],
    }

    # Check each cell's mapping
    barcode_suffix_counts = {}
    mapping_errors = []

    for idx, row in adata.obs.iterrows():
        barcode = row['barcode']
        sample_name = row['sample_name']
        treatment = row['treatment']

        # Extract suffix
        suffix = int(barcode.split('-')[-1])
        barcode_suffix_counts[suffix] = barcode_suffix_counts.get(suffix, 0) + 1

        # Verify sample name matches expected for this suffix
        if 1 <= suffix <= 16:
            expected_sample = EXPECTED_SAMPLE_ORDER[suffix - 1]
            if sample_name != expected_sample:
                mapping_errors.append({
                    "barcode": barcode,
                    "suffix": suffix,
                    "got_sample": sample_name,
                    "expected_sample": expected_sample,
                })

            # Verify treatment matches
            expected_treatment = EXPECTED_TREATMENT_MAP[expected_sample]
            if treatment != expected_treatment:
                mapping_errors.append({
                    "barcode": barcode,
                    "sample": sample_name,
                    "got_treatment": treatment,
                    "expected_treatment": expected_treatment,
                })

    results["n_cells_checked"] = len(adata.obs)
    results["n_mapping_errors"] = len(mapping_errors)
    results["mapping_correct"] = len(mapping_errors) == 0

    if mapping_errors:
        results["sample_errors"] = mapping_errors[:10]  # First 10

    # Verify all 16 suffixes are present
    results["suffix_distribution"] = dict(sorted(barcode_suffix_counts.items()))
    results["all_16_suffixes_present"] = set(barcode_suffix_counts.keys()) == set(range(1, 17))

    return results


def verify_no_filtering(adata: ad.AnnData) -> Dict[str, Any]:
    """Verify no cells or genes were filtered out."""
    orig_n_genes, orig_n_cells, _ = load_mtx_header()

    results = {
        "verification_type": "exact",
        "original_cells": orig_n_cells,
        "original_genes": orig_n_genes,
        "adata_cells": adata.n_obs,
        "adata_genes": adata.n_vars,
        "cells_filtered": orig_n_cells - adata.n_obs,
        "genes_filtered": orig_n_genes - adata.n_vars,
        "no_filtering_applied": (orig_n_cells == adata.n_obs) and (orig_n_genes == adata.n_vars),
    }

    return results


def verify_no_normalization(adata: ad.AnnData) -> Dict[str, Any]:
    """Check for signs of normalization, scaling, or transformation."""
    results = {
        "verification_type": "heuristic",
    }

    if sp.issparse(adata.X):
        # Sample non-zero values
        coo = adata.X.tocoo()
        sample_size = min(50000, len(coo.data))
        np.random.seed(42)  # Reproducibility
        sample_indices = np.random.choice(len(coo.data), sample_size, replace=False)
        sample_values = coo.data[sample_indices]

        # Check 1: Are values integers? (Raw counts should be)
        is_integer = np.allclose(sample_values, np.round(sample_values), rtol=1e-10)
        results["values_are_integers"] = bool(is_integer)

        # Check 2: Are there negative values? (Log-transform wouldn't, but scaling might)
        results["has_negative_values"] = bool((sample_values < 0).any())

        # Check 3: What's the range? Raw counts typically have large max values
        results["min_value"] = float(sample_values.min())
        results["max_value"] = float(sample_values.max())
        results["mean_value"] = float(sample_values.mean())

        # Check 4: Are there very small non-zero values? (Would indicate normalization)
        very_small = (sample_values > 0) & (sample_values < 0.01)
        results["has_very_small_nonzero"] = bool(very_small.any())
        results["n_very_small_nonzero"] = int(very_small.sum())

        # Check 5: Row sums - normalization would make them equal
        row_sums = np.array(adata.X.sum(axis=1)).flatten()
        results["row_sums_equal"] = bool(np.allclose(row_sums, row_sums[0]))
        results["row_sum_std"] = float(row_sums.std())
        results["row_sum_min"] = float(row_sums.min())
        results["row_sum_max"] = float(row_sums.max())

        # Conclusion
        results["likely_raw_counts"] = (
            is_integer and
            not results["has_negative_values"] and
            not results["has_very_small_nonzero"] and
            not results["row_sums_equal"]
        )

    return results


def verify_layers(adata: ad.AnnData) -> Dict[str, Any]:
    """Verify the layers in AnnData."""
    results = {
        "layers_present": list(adata.layers.keys()),
        "has_counts_layer": "counts" in adata.layers,
    }

    if results["has_counts_layer"]:
        # Verify counts layer matches X
        if sp.issparse(adata.X) and sp.issparse(adata.layers["counts"]):
            # Compare sparse matrices
            diff = adata.X - adata.layers["counts"]
            results["counts_equals_X"] = diff.nnz == 0
        else:
            results["counts_equals_X"] = "Could not compare (different formats)"

    return results


def run_audit() -> Dict[str, Any]:
    """Run complete audit of the ingestion pipeline."""
    print("=" * 70)
    print("GSE166321 INGESTION AUDIT")
    print("=" * 70)

    audit_results = {
        "audit_date": datetime.now().isoformat(),
        "files": {},
        "checks": {},
    }

    # Verify source files exist and record hashes
    print("\n[1/8] Verifying source file integrity...")
    for name, path in ORIGINAL_FILES.items():
        if path.exists():
            audit_results["files"][name] = {
                "path": str(path),
                "exists": True,
                "md5": compute_file_hash(path),
                "size_bytes": path.stat().st_size,
            }
            print(f"  {name}: {audit_results['files'][name]['md5']}")
        else:
            audit_results["files"][name] = {"exists": False}
            print(f"  {name}: FILE MISSING!")

    # Load AnnData
    print("\n[2/8] Loading processed AnnData...")
    if not PROCESSED_FILE.exists():
        print(f"  ERROR: {PROCESSED_FILE} not found!")
        return audit_results

    adata = ad.read_h5ad(PROCESSED_FILE)
    audit_results["files"]["processed"] = {
        "path": str(PROCESSED_FILE),
        "exists": True,
        "size_bytes": PROCESSED_FILE.stat().st_size,
    }
    print(f"  Loaded: {adata.n_obs} cells x {adata.n_vars} genes")

    # Dimension check
    print("\n[3/8] Verifying dimensions (EXACT)...")
    dim_results = verify_dimensions(adata)
    audit_results["checks"]["dimensions"] = dim_results
    status = "PASS" if dim_results["all_dimensions_match"] else "FAIL"
    print(f"  Cells: {dim_results['original_cells']} -> {dim_results['adata_cells']} [{status}]")
    print(f"  Genes: {dim_results['original_genes']} -> {dim_results['adata_genes']} [{status}]")
    print(f"  NNZ: {dim_results['original_nnz']} -> {dim_results['adata_nnz']} [{status}]")

    # No filtering check
    print("\n[4/8] Verifying no filtering applied (EXACT)...")
    filter_results = verify_no_filtering(adata)
    audit_results["checks"]["no_filtering"] = filter_results
    status = "PASS" if filter_results["no_filtering_applied"] else "FAIL"
    print(f"  Cells filtered: {filter_results['cells_filtered']} [{status}]")
    print(f"  Genes filtered: {filter_results['genes_filtered']} [{status}]")

    # Barcode verification
    print("\n[5/8] Verifying cell barcodes (EXACT)...")
    barcode_results = verify_barcodes(adata)
    audit_results["checks"]["barcodes"] = barcode_results
    status = "PASS" if barcode_results.get("exact_order_match", False) else "FAIL"
    print(f"  Count match: {barcode_results['count_match']}")
    print(f"  Exact order match: {barcode_results.get('exact_order_match', 'N/A')} [{status}]")

    # Feature verification
    print("\n[6/8] Verifying gene identifiers (EXACT)...")
    feature_results = verify_features(adata)
    audit_results["checks"]["features"] = feature_results
    print(f"  Count match: {feature_results['count_match']}")
    print(f"  Symbol match rate: {feature_results.get('symbol_match_rate', 'N/A'):.4f}")
    print(f"  Duplicates handled: {feature_results.get('n_duplicates_handled', 'N/A')}")
    print(f"  Gene IDs match: {feature_results.get('gene_ids_match', 'N/A')}")

    # Count integrity (spot check)
    print("\n[7/8] Verifying count values (SPOT CHECK, n=1000)...")
    count_results = verify_count_integrity(adata, n_samples=1000)
    audit_results["checks"]["count_integrity"] = count_results
    status = "PASS" if count_results["all_matched"] else "FAIL"
    print(f"  Matches: {count_results['matches']}/{count_results['n_samples']} [{status}]")
    print(f"  Match rate: {count_results['match_rate']:.4f}")
    if count_results["mismatch_details"]:
        print(f"  First mismatch: {count_results['mismatch_details'][0]}")

    # Normalization check
    print("\n[8/8] Checking for normalization/transformation (HEURISTIC)...")
    norm_results = verify_no_normalization(adata)
    audit_results["checks"]["no_normalization"] = norm_results
    status = "PASS" if norm_results.get("likely_raw_counts", False) else "WARN"
    print(f"  Values are integers: {norm_results.get('values_are_integers', 'N/A')} [{status}]")
    print(f"  Has negative values: {norm_results.get('has_negative_values', 'N/A')}")
    print(f"  Has very small non-zero: {norm_results.get('has_very_small_nonzero', 'N/A')}")
    print(f"  Row sums equal (normalized): {norm_results.get('row_sums_equal', 'N/A')}")
    print(f"  Value range: [{norm_results.get('min_value', 'N/A')}, {norm_results.get('max_value', 'N/A')}]")
    print(f"  Likely raw counts: {norm_results.get('likely_raw_counts', 'N/A')}")

    # Barcode-to-mouse mapping
    print("\n[9/8] Verifying barcode-to-sample mapping (EXACT)...")
    mapping_results = verify_barcode_mapping(adata)
    audit_results["checks"]["barcode_mapping"] = mapping_results
    status = "PASS" if mapping_results["mapping_correct"] else "FAIL"
    print(f"  Cells checked: {mapping_results['n_cells_checked']}")
    print(f"  Mapping errors: {mapping_results['n_mapping_errors']} [{status}]")
    print(f"  All 16 suffixes present: {mapping_results['all_16_suffixes_present']}")

    # Layers check
    print("\n[10/8] Verifying layers...")
    layer_results = verify_layers(adata)
    audit_results["checks"]["layers"] = layer_results
    print(f"  Layers: {layer_results['layers_present']}")
    print(f"  counts == X: {layer_results.get('counts_equals_X', 'N/A')}")

    # Summary
    print("\n" + "=" * 70)
    print("AUDIT SUMMARY")
    print("=" * 70)

    all_pass = True
    exact_checks = ["dimensions", "no_filtering", "barcodes", "barcode_mapping"]
    for check_name in exact_checks:
        check = audit_results["checks"].get(check_name, {})
        if check_name == "dimensions":
            passed = check.get("all_dimensions_match", False)
        elif check_name == "no_filtering":
            passed = check.get("no_filtering_applied", False)
        elif check_name == "barcodes":
            passed = check.get("exact_order_match", False)
        elif check_name == "barcode_mapping":
            passed = check.get("mapping_correct", False)
        else:
            passed = False

        status = "PASS" if passed else "FAIL"
        print(f"  {check_name}: {status} (EXACT verification)")
        if not passed:
            all_pass = False

    # Spot checks
    count_check = audit_results["checks"].get("count_integrity", {})
    passed = count_check.get("all_matched", False)
    status = "PASS" if passed else "FAIL"
    print(f"  count_integrity: {status} (SPOT CHECK, n=1000)")
    if not passed:
        all_pass = False

    # Heuristic checks
    norm_check = audit_results["checks"].get("no_normalization", {})
    passed = norm_check.get("likely_raw_counts", False)
    status = "PASS" if passed else "WARN"
    print(f"  no_normalization: {status} (HEURISTIC)")

    print(f"\nOVERALL: {'ALL CHECKS PASSED' if all_pass else 'SOME CHECKS FAILED'}")

    return audit_results


if __name__ == "__main__":
    results = run_audit()

    # Save audit results
    output_path = PROJECT_DIR / "docs" / "audit_results.json"
    with open(output_path, 'w') as f:
        json.dump(results, f, indent=2, default=str)
    print(f"\nAudit results saved to: {output_path}")
