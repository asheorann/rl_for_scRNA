#!/usr/bin/env python3
"""
GSE166321 Pilot Sample Ingestion
================================
Extends the ingestion pipeline to incorporate the 4 pilot mice.
Preserves original aggregate AnnData unchanged.

Pilot samples from RAW.tar:
- wtile1, wtile2: Entinostat-treated (E)
- wtilv1, wtilv2: Vehicle-treated (V)

Creates:
1. Separate pilot AnnData
2. Combined 20-mouse AnnData
3. Sample metadata export
4. Treatment-by-batch table
"""

import gzip
import hashlib
import json
from pathlib import Path
from datetime import datetime
from typing import Dict, List, Any

import numpy as np
import pandas as pd
import scipy.sparse as sp
import scipy.io as sio
import anndata as ad

PROJECT_DIR = Path(__file__).parent.parent
DATA_DIR = PROJECT_DIR / "data"
RAW_DIR = DATA_DIR / "raw"
PILOT_DIR = RAW_DIR / "pilot_samples"
PROCESSED_DIR = DATA_DIR / "processed"

# Pilot sample metadata from authors' code
# Source: 2_create_monocle3CDS.r and 1_scanpy_raw_data_preprocessing_filtering.ipynb
PILOT_SAMPLES = {
    "wtile1": {
        "gsm": "GSM5068516",
        "treatment": "E",
        "description": "Entinostat pilot 1",
        "sequencing_batch": "pilot",
    },
    "wtile2": {
        "gsm": "GSM5068517",
        "treatment": "E",
        "description": "Entinostat pilot 2",
        "sequencing_batch": "pilot",
    },
    "wtilv1": {
        "gsm": "GSM5068518",
        "treatment": "V",
        "description": "Vehicle pilot 1",
        "sequencing_batch": "pilot",
    },
    "wtilv2": {
        "gsm": "GSM5068519",
        "treatment": "V",
        "description": "Vehicle pilot 2",
        "sequencing_batch": "pilot",
    },
}


def compute_md5(filepath: Path) -> str:
    """Compute MD5 hash."""
    md5 = hashlib.md5()
    with open(filepath, 'rb') as f:
        for chunk in iter(lambda: f.read(8192), b''):
            md5.update(chunk)
    return md5.hexdigest()


def load_10x_mtx(sample_name: str, sample_dir: Path) -> Dict[str, Any]:
    """Load 10x format MTX files for a sample."""
    info = PILOT_SAMPLES[sample_name]
    prefix = f"{info['gsm']}_{sample_name}"

    matrix_file = sample_dir / f"{prefix}_matrix.mtx.gz"
    barcodes_file = sample_dir / f"{prefix}_barcodes.tsv.gz"
    features_file = sample_dir / f"{prefix}_features.tsv.gz"

    # Load matrix
    with gzip.open(matrix_file, 'rt') as f:
        # Skip comments
        line = f.readline()
        while line.startswith('%'):
            line = f.readline()
        dims = line.strip().split()
        n_genes, n_cells, nnz = int(dims[0]), int(dims[1]), int(dims[2])

        rows, cols, data = [], [], []
        for line in f:
            parts = line.strip().split()
            rows.append(int(parts[0]) - 1)
            cols.append(int(parts[1]) - 1)
            data.append(float(parts[2]))

    mtx = sp.coo_matrix((data, (rows, cols)), shape=(n_genes, n_cells)).tocsr()

    # Load barcodes
    barcodes = pd.read_csv(barcodes_file, sep='\t', header=None, compression='gzip')
    barcodes = barcodes.iloc[:, 0].tolist()

    # Load features
    features = pd.read_csv(features_file, sep='\t', header=None, compression='gzip')

    return {
        "matrix": mtx,  # genes x cells
        "barcodes": barcodes,
        "features": features,
        "n_cells": n_cells,
        "n_genes": n_genes,
        "nnz": nnz,
        "matrix_md5": compute_md5(matrix_file),
        "barcodes_md5": compute_md5(barcodes_file),
        "features_md5": compute_md5(features_file),
    }


def create_pilot_anndata() -> ad.AnnData:
    """Load all pilot samples and create combined AnnData."""
    print("Loading pilot samples...")

    all_matrices = []
    all_barcodes = []
    all_obs_data = []
    gene_info = None
    provenance = {}

    for sample_name, info in PILOT_SAMPLES.items():
        print(f"  Loading {sample_name}...")
        data = load_10x_mtx(sample_name, PILOT_DIR)

        # Store gene info from first sample (should be same for all)
        if gene_info is None:
            gene_info = data["features"]

        # Transpose: genes x cells -> cells x genes
        mtx_t = data["matrix"].T.tocsr()
        all_matrices.append(mtx_t)

        # Create unique barcodes with sample suffix
        unique_barcodes = [f"{bc}_{sample_name}" for bc in data["barcodes"]]
        all_barcodes.extend(unique_barcodes)

        # Create obs data for this sample
        for bc in unique_barcodes:
            all_obs_data.append({
                "barcode": bc,
                "original_barcode": bc.rsplit("_", 1)[0],
                "sample_name": sample_name,
                "gsm_id": info["gsm"],
                "treatment": info["treatment"],
                "sequencing_batch": info["sequencing_batch"],
                "is_pilot": True,
            })

        # Store provenance
        provenance[sample_name] = {
            "gsm": info["gsm"],
            "n_cells": data["n_cells"],
            "n_genes": data["n_genes"],
            "nnz": data["nnz"],
            "matrix_md5": data["matrix_md5"],
            "barcodes_md5": data["barcodes_md5"],
            "features_md5": data["features_md5"],
        }

        print(f"    {data['n_cells']} cells, {data['n_genes']} genes")

    # Concatenate matrices
    print("  Concatenating matrices...")
    combined_matrix = sp.vstack(all_matrices).tocsr()

    # Create obs DataFrame
    obs = pd.DataFrame(all_obs_data)
    obs.index = all_barcodes

    # Create var DataFrame
    var = pd.DataFrame(index=gene_info.iloc[:, 1].values)  # Gene symbols
    var["gene_id"] = gene_info.iloc[:, 0].values  # Ensembl IDs
    if gene_info.shape[1] > 2:
        var["feature_type"] = gene_info.iloc[:, 2].values

    # Handle duplicate gene names
    n_dups = var.index.duplicated().sum()
    if n_dups > 0:
        print(f"  Making {n_dups} duplicate gene names unique")
        var.index = pd.Index(var.index).to_series().reset_index(drop=True)
        # Make unique
        seen = {}
        new_names = []
        for name in var.index:
            if name in seen:
                seen[name] += 1
                new_names.append(f"{name}-{seen[name]}")
            else:
                seen[name] = 0
                new_names.append(name)
        var.index = new_names

    # Create AnnData
    adata = ad.AnnData(X=combined_matrix, obs=obs, var=var)
    adata.layers["counts"] = adata.X.copy()

    # Add provenance
    adata.uns["pilot_provenance"] = provenance
    adata.uns["data_source"] = {
        "geo_accession": "GSE166321",
        "source_file": "GSE166321_RAW.tar",
        "sample_type": "pilot",
        "ingest_date": datetime.now().isoformat(),
    }

    print(f"  Created pilot AnnData: {adata.n_obs} cells x {adata.n_vars} genes")
    return adata


def load_aggregate_metadata() -> pd.DataFrame:
    """Load metadata from existing aggregate AnnData without loading full matrix."""
    import h5py

    h5_path = PROCESSED_DIR / "GSE166321_raw.h5ad"

    with h5py.File(h5_path, 'r') as f:
        obs = f['obs']

        # Get barcodes
        barcodes = obs['_index'][:]
        if isinstance(barcodes[0], bytes):
            barcodes = [b.decode() for b in barcodes]

        # Get categorical columns
        metadata = {"barcode": barcodes}

        for key in ['sample_name', 'treatment', 'sequencing_run', 'mouse_id']:
            if key in obs:
                data = obs[key]
                if isinstance(data, h5py.Group) and 'categories' in data:
                    cats = data['categories'][:]
                    if isinstance(cats[0], bytes):
                        cats = [c.decode() for c in cats]
                    codes = data['codes'][:]
                    metadata[key] = [cats[c] for c in codes]

    return pd.DataFrame(metadata)


def create_combined_sample_metadata(pilot_adata: ad.AnnData) -> pd.DataFrame:
    """Create combined sample-level metadata for all 20 mice."""

    # Aggregate metadata
    agg_meta = load_aggregate_metadata()

    # Aggregate sample summary
    agg_samples = agg_meta.groupby(['sample_name', 'treatment', 'sequencing_run', 'mouse_id']).size().reset_index(name='n_cells')
    agg_samples['is_pilot'] = False
    agg_samples['data_source'] = 'aggregate'

    # Pilot sample summary - use sample_name only since each sample has unique treatment
    pilot_summary = []
    for sample_name, info in PILOT_SAMPLES.items():
        n_cells = (pilot_adata.obs['sample_name'] == sample_name).sum()
        pilot_summary.append({
            'sample_name': sample_name,
            'treatment': info['treatment'],
            'sequencing_run': 'pilot',
            'n_cells': n_cells,
            'is_pilot': True,
            'data_source': 'pilot',
        })

    pilot_samples = pd.DataFrame(pilot_summary)

    # Assign mouse IDs to pilot samples
    # Based on authors' code: pilot samples are additional replicates
    pilot_mouse_map = {
        "wtile1": "E_3",  # 3rd E mouse (pilot)
        "wtile2": "E_4",  # 4th E mouse (pilot)
        "wtilv1": "V_3",  # 3rd V mouse (pilot)
        "wtilv2": "V_4",  # 4th V mouse (pilot)
    }
    pilot_samples['mouse_id'] = pilot_samples['sample_name'].map(pilot_mouse_map)

    # Combine
    combined = pd.concat([agg_samples, pilot_samples], ignore_index=True)

    # Create stable internal IDs
    combined['internal_sample_id'] = range(1, len(combined) + 1)

    # Reorder columns
    combined = combined[['internal_sample_id', 'sample_name', 'mouse_id', 'treatment',
                         'sequencing_run', 'n_cells', 'is_pilot', 'data_source']]

    return combined


def create_treatment_batch_table(sample_meta: pd.DataFrame) -> pd.DataFrame:
    """Create treatment-by-batch table showing mice per combination."""
    pivot = sample_meta.pivot_table(
        index='treatment',
        columns='sequencing_run',
        values='mouse_id',
        aggfunc='count',
        fill_value=0
    )

    # Add totals
    pivot['Total'] = pivot.sum(axis=1)
    pivot.loc['Total'] = pivot.sum(axis=0)

    return pivot


def validate_experimental_design(sample_meta: pd.DataFrame) -> Dict[str, Any]:
    """Validate against documented 20-mouse design."""
    validation = {
        "expected_mice": 20,
        "found_mice": sample_meta['mouse_id'].nunique(),
        "issues": [],
        "warnings": [],
    }

    # Check total mice
    if validation["found_mice"] != validation["expected_mice"]:
        validation["issues"].append(
            f"Expected 20 mice, found {validation['found_mice']}"
        )

    # Check treatment distribution
    expected_per_treatment = {"V": 4, "E": 4, "EC": 4, "EP": 4, "EPC": 4}
    actual_per_treatment = sample_meta.groupby('treatment')['mouse_id'].nunique().to_dict()

    for treatment, expected in expected_per_treatment.items():
        actual = actual_per_treatment.get(treatment, 0)
        if actual != expected:
            validation["issues"].append(
                f"Treatment {treatment}: expected {expected} mice, found {actual}"
            )

    # Check batch distribution
    batch_counts = sample_meta.groupby('sequencing_run')['mouse_id'].nunique().to_dict()
    validation["mice_per_batch"] = batch_counts

    # Note pilot limitation
    pilot_samples = sample_meta[sample_meta['is_pilot']]
    if len(pilot_samples) > 0:
        validation["warnings"].append(
            "Pilot samples (wtile1, wtile2, wtilv1, wtilv2) are assigned mouse IDs E_3, E_4, V_3, V_4 "
            "based on treatment only. Individual mouse identity cannot be verified from public data."
        )

    validation["passed"] = len(validation["issues"]) == 0

    return validation


def run_pilot_ingestion():
    """Run the pilot sample ingestion pipeline."""
    print("=" * 70)
    print("GSE166321 PILOT SAMPLE INGESTION")
    print("=" * 70)

    # Create pilot AnnData
    print("\n[1/5] Loading pilot samples...")
    pilot_adata = create_pilot_anndata()

    # Save pilot AnnData
    pilot_path = PROCESSED_DIR / "GSE166321_pilot.h5ad"
    print(f"\n[2/5] Saving pilot AnnData to {pilot_path}...")
    pilot_adata.write_h5ad(pilot_path)
    print(f"  Size: {pilot_path.stat().st_size / 1024 / 1024:.1f} MB")

    # Create combined sample metadata
    print("\n[3/5] Creating combined sample metadata...")
    sample_meta = create_combined_sample_metadata(pilot_adata)
    print(f"  Total samples: {len(sample_meta)}")
    print(f"  Total cells: {sample_meta['n_cells'].sum():,}")

    # Validate experimental design
    print("\n[4/5] Validating experimental design...")
    validation = validate_experimental_design(sample_meta)
    print(f"  Expected mice: {validation['expected_mice']}")
    print(f"  Found mice: {validation['found_mice']}")
    if validation["issues"]:
        print("  ISSUES:")
        for issue in validation["issues"]:
            print(f"    - {issue}")
    if validation["warnings"]:
        print("  WARNINGS:")
        for warning in validation["warnings"]:
            print(f"    - {warning}")
    print(f"  Validation: {'PASSED' if validation['passed'] else 'FAILED'}")

    # Create treatment-by-batch table
    print("\n[5/5] Creating treatment-by-batch table...")
    batch_table = create_treatment_batch_table(sample_meta)
    print("\n  Mice per treatment × batch:")
    print(batch_table.to_string())

    # Save outputs
    print("\n" + "=" * 70)
    print("SAVING OUTPUTS")
    print("=" * 70)

    # Sample metadata CSV
    meta_path = PROCESSED_DIR / "sample_metadata.csv"
    sample_meta.to_csv(meta_path, index=False)
    print(f"  Sample metadata: {meta_path}")

    # Treatment-by-batch table
    batch_path = PROCESSED_DIR / "treatment_batch_table.csv"
    batch_table.to_csv(batch_path)
    print(f"  Treatment-batch table: {batch_path}")

    # Validation results
    val_path = PROJECT_DIR / "docs" / "pilot_validation.json"
    with open(val_path, 'w') as f:
        json.dump(validation, f, indent=2)
    print(f"  Validation results: {val_path}")

    # Provenance record
    provenance = {
        "ingest_date": datetime.now().isoformat(),
        "pilot_samples": pilot_adata.uns.get("pilot_provenance", {}),
        "aggregate_preserved": True,
        "aggregate_path": str(PROCESSED_DIR / "GSE166321_raw.h5ad"),
        "total_cells_aggregate": 57029,
        "total_cells_pilot": pilot_adata.n_obs,
        "total_cells_combined": 57029 + pilot_adata.n_obs,
    }
    prov_path = PROJECT_DIR / "docs" / "pilot_provenance.json"
    with open(prov_path, 'w') as f:
        json.dump(provenance, f, indent=2)
    print(f"  Provenance record: {prov_path}")

    # Summary
    print("\n" + "=" * 70)
    print("SUMMARY")
    print("=" * 70)
    print(f"\nPilot samples loaded: 4")
    print(f"Pilot cells: {pilot_adata.n_obs:,}")
    print(f"Aggregate cells (preserved): 57,029")
    print(f"Combined total: {57029 + pilot_adata.n_obs:,}")
    print(f"\nMice by treatment:")
    for treatment in ["V", "E", "EC", "EP", "EPC"]:
        count = sample_meta[sample_meta['treatment'] == treatment]['mouse_id'].nunique()
        print(f"  {treatment}: {count} mice")

    return pilot_adata, sample_meta, validation


if __name__ == "__main__":
    pilot_adata, sample_meta, validation = run_pilot_ingestion()
