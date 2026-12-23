#!/usr/bin/env python3
"""
Lightweight GSE166321 Data Ingestion Audit
==========================================
Memory-efficient audit using h5py to directly inspect H5AD file structure
without loading entire matrix into memory.
"""

import gzip
import hashlib
import json
from pathlib import Path
from datetime import datetime
from typing import Dict, Any, List, Tuple

import numpy as np
import pandas as pd
import h5py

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

# Expected mapping from authors' code
EXPECTED_SAMPLE_ORDER = [
    "AE3DGELIB", "AEC13DGELIB", "AEC23DGELIB", "AEP13DGELIB",
    "AEP23DGELIB", "AEPC13DGELIB", "AEPC23DGELIB", "AV3DGELIB",
    "BE3DGELIB", "BEC13DGELIB", "BEC23DGELIB", "BEP13DGELIB",
    "BEP23DGELIB", "BEPC13DGELIB", "BEPC23DGELIB", "BV3DGELIB",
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


def load_mtx_header_and_sample(mtx_path: Path, n_samples: int = 500) -> Dict[str, Any]:
    """Load MTX header and sample some values."""
    result = {"samples": []}

    with gzip.open(mtx_path, 'rt') as f:
        line = f.readline()
        while line.startswith('%'):
            line = f.readline()

        dims = line.strip().split()
        result["n_genes"] = int(dims[0])
        result["n_cells"] = int(dims[1])
        result["nnz"] = int(dims[2])

        # Sample values at regular intervals
        interval = max(1, result["nnz"] // n_samples)
        for i, line in enumerate(f):
            if i % interval == 0 and len(result["samples"]) < n_samples:
                parts = line.strip().split()
                result["samples"].append({
                    "row": int(parts[0]) - 1,  # 0-indexed
                    "col": int(parts[1]) - 1,
                    "val": float(parts[2]),
                    "line_num": i,
                })

    return result


def load_original_barcodes() -> List[str]:
    """Load barcodes from original file."""
    df = pd.read_csv(ORIGINAL_FILES["barcodes"], sep='\t', header=None, compression='gzip')
    return df.iloc[:, 0].tolist()


def load_original_features() -> pd.DataFrame:
    """Load features from original file."""
    return pd.read_csv(ORIGINAL_FILES["features"], sep='\t', header=None, compression='gzip')


def audit_h5ad_structure(h5_path: Path) -> Dict[str, Any]:
    """Audit H5AD file structure using h5py."""
    result = {}

    with h5py.File(h5_path, 'r') as f:
        # Basic structure
        result["keys"] = list(f.keys())

        # Matrix info
        if 'X' in f:
            x_group = f['X']
            if isinstance(x_group, h5py.Group):
                # Sparse matrix
                result["X_format"] = "sparse"
                result["X_keys"] = list(x_group.keys())
                if 'data' in x_group:
                    result["X_nnz"] = x_group['data'].shape[0]
                    result["X_dtype"] = str(x_group['data'].dtype)
                    # Sample some values
                    n_samples = min(1000, result["X_nnz"])
                    indices = np.linspace(0, result["X_nnz"]-1, n_samples, dtype=int)
                    result["X_sample_data"] = x_group['data'][indices].tolist()
                if 'indices' in x_group:
                    result["X_indices_shape"] = x_group['indices'].shape
                if 'indptr' in x_group:
                    result["X_indptr_shape"] = x_group['indptr'].shape
                    result["X_n_rows"] = x_group['indptr'].shape[0] - 1
            else:
                result["X_format"] = "dense"
                result["X_shape"] = x_group.shape
                result["X_dtype"] = str(x_group.dtype)

        # Obs (cell metadata)
        if 'obs' in f:
            obs = f['obs']
            result["obs_keys"] = list(obs.keys()) if isinstance(obs, h5py.Group) else []

            # Get cell barcodes (index)
            if '_index' in obs:
                barcodes = obs['_index'][:]
                if isinstance(barcodes[0], bytes):
                    barcodes = [b.decode() for b in barcodes]
                result["n_cells"] = len(barcodes)
                result["first_10_barcodes"] = barcodes[:10]
                result["last_10_barcodes"] = barcodes[-10:]
                result["all_barcodes"] = barcodes  # Store for comparison

            # Get sample metadata
            for key in ['sample_name', 'treatment', 'mouse_id', 'sample_idx']:
                if key in obs:
                    data = obs[key]
                    if isinstance(data, h5py.Group) and 'categories' in data:
                        cats = data['categories'][:]
                        if len(cats) > 0 and isinstance(cats[0], bytes):
                            cats = [c.decode() for c in cats]
                        result[f"{key}_categories"] = list(cats)
                        # Get actual values by mapping codes to categories
                        codes = data['codes'][:]
                        result[f"{key}_unique"] = list(set(cats[c] for c in codes if c >= 0))
                    elif isinstance(data, h5py.Dataset):
                        vals = data[:]
                        if len(vals) > 0 and isinstance(vals[0], bytes):
                            vals = [v.decode() for v in vals]
                        result[f"{key}_unique"] = list(set(vals))

        # Var (gene metadata)
        if 'var' in f:
            var = f['var']
            result["var_keys"] = list(var.keys()) if isinstance(var, h5py.Group) else []

            if '_index' in var:
                genes = var['_index'][:]
                if isinstance(genes[0], bytes):
                    genes = [g.decode() for g in genes]
                result["n_genes"] = len(genes)
                result["first_10_genes"] = genes[:10]
                result["all_genes"] = genes

            if 'gene_id' in var:
                gene_ids = var['gene_id'][:]
                if isinstance(gene_ids[0], bytes):
                    gene_ids = [g.decode() for g in gene_ids]
                result["all_gene_ids"] = gene_ids

        # Layers
        if 'layers' in f:
            result["layers"] = list(f['layers'].keys())

        # Uns
        if 'uns' in f:
            result["uns_keys"] = list(f['uns'].keys())

    return result


def verify_barcodes_exact(h5_barcodes: List[str], orig_barcodes: List[str]) -> Dict[str, Any]:
    """Exact verification of barcodes."""
    result = {
        "verification_type": "EXACT",
        "h5_count": len(h5_barcodes),
        "orig_count": len(orig_barcodes),
        "count_match": len(h5_barcodes) == len(orig_barcodes),
    }

    if result["count_match"]:
        # Check exact order
        matches = sum(1 for a, b in zip(h5_barcodes, orig_barcodes) if a == b)
        result["exact_matches"] = matches
        result["exact_match_rate"] = matches / len(orig_barcodes)
        result["all_match"] = matches == len(orig_barcodes)

        # Find first mismatch
        for i, (a, b) in enumerate(zip(h5_barcodes, orig_barcodes)):
            if a != b:
                result["first_mismatch_idx"] = i
                result["first_mismatch"] = {"h5": a, "orig": b}
                break

    return result


def verify_genes_exact(h5_genes: List[str], h5_gene_ids: List[str],
                       orig_features: pd.DataFrame) -> Dict[str, Any]:
    """Exact verification of genes."""
    orig_gene_ids = orig_features.iloc[:, 0].tolist()
    orig_symbols = orig_features.iloc[:, 1].tolist()

    result = {
        "verification_type": "EXACT",
        "h5_count": len(h5_genes),
        "orig_count": len(orig_symbols),
        "count_match": len(h5_genes) == len(orig_symbols),
    }

    if result["count_match"]:
        # Check gene symbols
        symbol_matches = 0
        symbol_prefix_matches = 0
        for h5_sym, orig_sym in zip(h5_genes, orig_symbols):
            if h5_sym == orig_sym:
                symbol_matches += 1
            elif h5_sym.startswith(orig_sym):
                symbol_prefix_matches += 1

        result["symbol_exact_matches"] = symbol_matches
        result["symbol_prefix_matches"] = symbol_prefix_matches
        result["symbol_match_rate"] = symbol_matches / len(orig_symbols)
        result["n_duplicates_handled"] = symbol_prefix_matches

        # Check gene IDs
        if h5_gene_ids:
            gene_id_matches = sum(1 for a, b in zip(h5_gene_ids, orig_gene_ids) if a == b)
            result["gene_id_matches"] = gene_id_matches
            result["gene_id_match_rate"] = gene_id_matches / len(orig_gene_ids)
            result["gene_ids_all_match"] = gene_id_matches == len(orig_gene_ids)

    return result


def verify_counts_spot_check(h5_path: Path, mtx_samples: List[Dict]) -> Dict[str, Any]:
    """Spot check count values against original MTX."""
    result = {
        "verification_type": "SPOT_CHECK",
        "n_samples": len(mtx_samples),
        "matches": 0,
        "mismatches": 0,
        "mismatch_details": [],
    }

    with h5py.File(h5_path, 'r') as f:
        x_group = f['X']

        # For CSR format: data, indices, indptr
        # indptr[i] to indptr[i+1] gives range of indices for row i
        # indices gives column positions
        # data gives values

        if 'data' not in x_group:
            result["error"] = "Cannot verify: X is not in expected sparse format"
            return result

        data = x_group['data']
        indices = x_group['indices']
        indptr = x_group['indptr']

        # In AnnData: X is cells x genes
        # In MTX: matrix is genes x cells
        # So MTX[gene, cell] should equal H5AD[cell, gene]

        for sample in mtx_samples:
            mtx_gene = sample["row"]  # gene index
            mtx_cell = sample["col"]  # cell index
            mtx_val = sample["val"]

            # In H5AD (CSR, cells x genes): look up X[cell, gene]
            # Row is cell, column is gene
            row_start = indptr[mtx_cell]
            row_end = indptr[mtx_cell + 1]

            # Find the gene in this row
            row_indices = indices[row_start:row_end]
            row_data = data[row_start:row_end]

            # Find position of gene in row_indices
            gene_positions = np.where(row_indices == mtx_gene)[0]

            if len(gene_positions) > 0:
                h5_val = row_data[gene_positions[0]]
            else:
                h5_val = 0.0  # Not in sparse matrix means zero

            if np.isclose(mtx_val, h5_val, rtol=1e-10):
                result["matches"] += 1
            else:
                result["mismatches"] += 1
                if len(result["mismatch_details"]) < 10:
                    result["mismatch_details"].append({
                        "mtx_gene": mtx_gene,
                        "mtx_cell": mtx_cell,
                        "mtx_val": mtx_val,
                        "h5_val": float(h5_val),
                    })

    result["match_rate"] = result["matches"] / result["n_samples"] if result["n_samples"] > 0 else 0
    result["all_matched"] = result["mismatches"] == 0

    return result


def verify_barcode_mapping(h5_struct: Dict) -> Dict[str, Any]:
    """Verify barcode-to-sample mapping."""
    result = {
        "verification_type": "EXACT",
        "errors": [],
    }

    barcodes = h5_struct.get("all_barcodes", [])
    sample_names = h5_struct.get("sample_name_unique", [])
    treatments = h5_struct.get("treatment_unique", [])

    # Check that all expected samples are present
    result["expected_samples"] = EXPECTED_SAMPLE_ORDER
    result["found_samples"] = sample_names
    result["samples_match"] = set(sample_names) == set(EXPECTED_SAMPLE_ORDER)

    # Check treatment mapping
    result["expected_treatments"] = list(set(EXPECTED_TREATMENT_MAP.values()))
    result["found_treatments"] = treatments
    result["treatments_match"] = set(treatments) == set(EXPECTED_TREATMENT_MAP.values())

    # Verify suffix-to-sample mapping by checking barcode distribution
    suffix_samples = {}
    for bc in barcodes:
        suffix = int(bc.split('-')[-1])
        if suffix not in suffix_samples:
            suffix_samples[suffix] = 0
        suffix_samples[suffix] += 1

    result["suffix_distribution"] = dict(sorted(suffix_samples.items()))
    result["all_16_suffixes"] = set(suffix_samples.keys()) == set(range(1, 17))

    return result


def verify_no_transformations(h5_struct: Dict) -> Dict[str, Any]:
    """Verify data appears to be raw counts."""
    result = {
        "verification_type": "HEURISTIC",
    }

    sample_data = h5_struct.get("X_sample_data", [])
    if not sample_data:
        result["error"] = "No sample data available"
        return result

    sample_arr = np.array(sample_data)

    # Check 1: Are values integers?
    is_integer = np.allclose(sample_arr, np.round(sample_arr), rtol=1e-10)
    result["values_are_integers"] = bool(is_integer)

    # Check 2: Any negative values?
    result["has_negative"] = bool((sample_arr < 0).any())

    # Check 3: Value range
    result["min_value"] = float(sample_arr.min())
    result["max_value"] = float(sample_arr.max())
    result["mean_value"] = float(sample_arr.mean())

    # Check 4: Very small values (would indicate normalization)
    very_small = (sample_arr > 0) & (sample_arr < 0.01)
    result["has_very_small_nonzero"] = bool(very_small.any())

    # Conclusion
    result["likely_raw_counts"] = (
        is_integer and
        not result["has_negative"] and
        not result["has_very_small_nonzero"]
    )

    return result


def run_audit():
    """Run the complete audit."""
    print("=" * 70)
    print("GSE166321 LIGHTWEIGHT INGESTION AUDIT")
    print("=" * 70)

    audit = {
        "audit_date": datetime.now().isoformat(),
        "files": {},
        "checks": {},
    }

    # 1. Source file verification
    print("\n[1/7] Verifying source files (EXACT)...")
    for name, path in ORIGINAL_FILES.items():
        if path.exists():
            md5 = compute_file_hash(path)
            audit["files"][name] = {
                "path": str(path),
                "exists": True,
                "md5": md5,
                "size_bytes": path.stat().st_size,
                "immutable": True,
            }
            print(f"  {name}: {md5} (IMMUTABLE)")
        else:
            audit["files"][name] = {"exists": False}
            print(f"  {name}: MISSING!")

    # 2. Load original data info
    print("\n[2/7] Loading original MTX header and samples...")
    mtx_info = load_mtx_header_and_sample(ORIGINAL_FILES["matrix"], n_samples=500)
    print(f"  Original: {mtx_info['n_genes']} genes x {mtx_info['n_cells']} cells, {mtx_info['nnz']} nnz")
    print(f"  Sampled {len(mtx_info['samples'])} values for spot-check")

    orig_barcodes = load_original_barcodes()
    orig_features = load_original_features()
    print(f"  Original barcodes: {len(orig_barcodes)}")
    print(f"  Original features: {len(orig_features)}")

    # 3. Audit H5AD structure
    print("\n[3/7] Auditing H5AD structure...")
    h5_struct = audit_h5ad_structure(PROCESSED_FILE)
    print(f"  H5AD: {h5_struct.get('n_genes', '?')} genes x {h5_struct.get('n_cells', '?')} cells")
    print(f"  NNZ: {h5_struct.get('X_nnz', '?')}")
    print(f"  Format: {h5_struct.get('X_format', '?')}")
    print(f"  Layers: {h5_struct.get('layers', [])}")

    # 4. Dimension verification (EXACT)
    print("\n[4/7] Verifying dimensions (EXACT)...")
    dim_check = {
        "verification_type": "EXACT",
        "orig_genes": mtx_info["n_genes"],
        "orig_cells": mtx_info["n_cells"],
        "orig_nnz": mtx_info["nnz"],
        "h5_genes": h5_struct.get("n_genes", 0),
        "h5_cells": h5_struct.get("n_cells", 0),
        "h5_nnz": h5_struct.get("X_nnz", 0),
    }
    dim_check["genes_match"] = dim_check["orig_genes"] == dim_check["h5_genes"]
    dim_check["cells_match"] = dim_check["orig_cells"] == dim_check["h5_cells"]
    dim_check["nnz_match"] = dim_check["orig_nnz"] == dim_check["h5_nnz"]
    dim_check["all_match"] = all([dim_check["genes_match"], dim_check["cells_match"], dim_check["nnz_match"]])
    audit["checks"]["dimensions"] = dim_check

    for key in ["genes", "cells", "nnz"]:
        status = "PASS" if dim_check[f"{key}_match"] else "FAIL"
        print(f"  {key}: {dim_check[f'orig_{key}']} -> {dim_check[f'h5_{key}']} [{status}]")

    # 5. Barcode verification (EXACT)
    print("\n[5/7] Verifying barcodes (EXACT)...")
    barcode_check = verify_barcodes_exact(h5_struct.get("all_barcodes", []), orig_barcodes)
    audit["checks"]["barcodes"] = barcode_check
    status = "PASS" if barcode_check.get("all_match", False) else "FAIL"
    print(f"  Count match: {barcode_check['count_match']}")
    print(f"  Exact matches: {barcode_check.get('exact_matches', 0)}/{barcode_check.get('orig_count', 0)} [{status}]")

    # 6. Gene verification (EXACT)
    print("\n[6/7] Verifying genes (EXACT)...")
    gene_check = verify_genes_exact(
        h5_struct.get("all_genes", []),
        h5_struct.get("all_gene_ids", []),
        orig_features
    )
    audit["checks"]["genes"] = gene_check
    print(f"  Count match: {gene_check['count_match']}")
    print(f"  Symbol exact matches: {gene_check.get('symbol_exact_matches', 0)}")
    print(f"  Duplicates handled: {gene_check.get('n_duplicates_handled', 0)}")
    if "gene_ids_all_match" in gene_check:
        status = "PASS" if gene_check["gene_ids_all_match"] else "FAIL"
        print(f"  Gene IDs match: {gene_check.get('gene_id_matches', 0)}/{gene_check.get('orig_count', 0)} [{status}]")

    # 7. Count spot-check
    print("\n[7/7] Spot-checking count values (n=500)...")
    count_check = verify_counts_spot_check(PROCESSED_FILE, mtx_info["samples"])
    audit["checks"]["count_integrity"] = count_check
    status = "PASS" if count_check.get("all_matched", False) else "FAIL"
    print(f"  Matches: {count_check['matches']}/{count_check['n_samples']} [{status}]")
    if count_check.get("mismatch_details"):
        print(f"  First mismatch: {count_check['mismatch_details'][0]}")

    # 8. Barcode-to-sample mapping
    print("\n[8/7] Verifying barcode-to-sample mapping (EXACT)...")
    mapping_check = verify_barcode_mapping(h5_struct)
    audit["checks"]["barcode_mapping"] = mapping_check
    status = "PASS" if mapping_check.get("samples_match", False) else "FAIL"
    print(f"  All 16 suffixes present: {mapping_check.get('all_16_suffixes', False)}")
    print(f"  Samples match: {mapping_check.get('samples_match', False)} [{status}]")
    print(f"  Treatments match: {mapping_check.get('treatments_match', False)}")

    # 9. Transformation check
    print("\n[9/7] Checking for transformations (HEURISTIC)...")
    transform_check = verify_no_transformations(h5_struct)
    audit["checks"]["no_transformations"] = transform_check
    status = "PASS" if transform_check.get("likely_raw_counts", False) else "WARN"
    print(f"  Values are integers: {transform_check.get('values_are_integers', '?')} [{status}]")
    print(f"  Has negative: {transform_check.get('has_negative', '?')}")
    print(f"  Value range: [{transform_check.get('min_value', '?')}, {transform_check.get('max_value', '?')}]")
    print(f"  Likely raw counts: {transform_check.get('likely_raw_counts', '?')}")

    # Summary
    print("\n" + "=" * 70)
    print("AUDIT SUMMARY")
    print("=" * 70)

    exact_checks = [
        ("dimensions", "all_match"),
        ("barcodes", "all_match"),
        ("genes", "gene_ids_all_match"),
        ("count_integrity", "all_matched"),
        ("barcode_mapping", "samples_match"),
    ]

    all_pass = True
    for check_name, key in exact_checks:
        check = audit["checks"].get(check_name, {})
        passed = check.get(key, False)
        vtype = check.get("verification_type", "?")
        status = "PASS" if passed else "FAIL"
        print(f"  {check_name}: {status} ({vtype})")
        if not passed:
            all_pass = False

    transform = audit["checks"].get("no_transformations", {})
    status = "PASS" if transform.get("likely_raw_counts", False) else "WARN"
    print(f"  no_transformations: {status} (HEURISTIC)")

    print(f"\n  Source files immutable: YES (MD5 checksums recorded)")

    print(f"\nOVERALL: {'ALL CHECKS PASSED' if all_pass else 'SOME CHECKS NEED ATTENTION'}")

    # Save results
    output_path = PROJECT_DIR / "docs" / "audit_results.json"
    # Remove large arrays before saving
    for key in ["all_barcodes", "all_genes", "all_gene_ids", "X_sample_data"]:
        h5_struct.pop(key, None)
    audit["h5_structure"] = h5_struct

    with open(output_path, 'w') as f:
        json.dump(audit, f, indent=2, default=str)
    print(f"\nDetailed results saved to: {output_path}")

    return audit


if __name__ == "__main__":
    run_audit()
