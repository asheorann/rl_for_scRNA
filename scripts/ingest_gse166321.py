#!/usr/bin/env python3
"""
GSE166321 Data Ingestion Pipeline
=================================
Downloads and processes single-cell RNA-seq data from Sidiropoulos et al. (2022)
"Entinostat Decreases Immune Suppression to Promote Antitumor Responses
in a HER2+ Breast Tumor Microenvironment"

Produces an immutable AnnData object with:
- Raw counts (sparse matrix)
- Cell-level metadata: mouse_id, treatment, batch, sequencing_run
- Gene annotations

Sources:
- GEO: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE166321
- GitHub: https://github.com/Dimitri-Sid/Entinostat_ICI_scRNAseq
"""

import os
import sys
import gzip
import hashlib
import logging
from pathlib import Path
from typing import Dict, Tuple, Optional
from datetime import datetime
import urllib.request
import shutil

import numpy as np
import pandas as pd
import scipy.sparse as sp
import anndata as ad

# Configure logging
logging.basicConfig(
    level=logging.INFO,
    format='%(asctime)s - %(levelname)s - %(message)s'
)
logger = logging.getLogger(__name__)

# =============================================================================
# Configuration
# =============================================================================

GEO_FTP_BASE = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE166nnn/GSE166321/suppl"

GEO_FILES = {
    "matrix": "GSE166321_aggrmatrix.mtx.gz",
    "barcodes": "GSE166321_aggrbarcodes.tsv.gz",
    "features": "GSE166321_aggrfeatures.tsv.gz",
}

# Sample-to-treatment mapping derived from 2_create_monocle3CDS.r
# The aggregated matrix contains 16 samples from two sequencing runs (A and B)
# Each sample has a unique barcode suffix (-1 through -16)

# Order of samples in the aggregated matrix (inferred from R script)
# This maps the barcode suffix index to sample name
SAMPLE_ORDER_AGGR = [
    # Run A samples (suffixes -1 through -8)
    "AE3DGELIB",      # -1  (E treatment)
    "AEC13DGELIB",    # -2  (EC treatment)
    "AEC23DGELIB",    # -3  (EC treatment)
    "AEP13DGELIB",    # -4  (EP treatment)
    "AEP23DGELIB",    # -5  (EP treatment)
    "AEPC13DGELIB",   # -6  (EPC treatment)
    "AEPC23DGELIB",   # -7  (EPC treatment)
    "AV3DGELIB",      # -8  (V treatment)
    # Run B samples (suffixes -9 through -16)
    "BE3DGELIB",      # -9  (E treatment)
    "BEC13DGELIB",    # -10 (EC treatment)
    "BEC23DGELIB",    # -11 (EC treatment)
    "BEP13DGELIB",    # -12 (EP treatment)
    "BEP23DGELIB",    # -13 (EP treatment)
    "BEPC13DGELIB",   # -14 (EPC treatment)
    "BEPC23DGELIB",   # -15 (EPC treatment)
    "BV3DGELIB",      # -16 (V treatment)
]

# Treatment assignments (from R script)
TREATMENT_MAP = {
    # Vehicle (V) - control
    "AV3DGELIB": "V",
    "BV3DGELIB": "V",
    # Entinostat alone (E)
    "AE3DGELIB": "E",
    "BE3DGELIB": "E",
    # Entinostat + anti-CTLA-4 (EC)
    "AEC13DGELIB": "EC",
    "AEC23DGELIB": "EC",
    "BEC13DGELIB": "EC",
    "BEC23DGELIB": "EC",
    # Entinostat + anti-PD-1 (EP)
    "AEP13DGELIB": "EP",
    "AEP23DGELIB": "EP",
    "BEP13DGELIB": "EP",
    "BEP23DGELIB": "EP",
    # Entinostat + anti-PD-1 + anti-CTLA-4 (EPC)
    "AEPC13DGELIB": "EPC",
    "AEPC23DGELIB": "EPC",
    "BEPC13DGELIB": "EPC",
    "BEPC23DGELIB": "EPC",
}

# Sequencing run assignments
RUN_MAP = {name: "A" if name.startswith("A") else "B" for name in SAMPLE_ORDER_AGGR}

# Mouse IDs (biological replicates within treatment)
# Each sample is a unique mouse. For treatments with 4 samples (EC, EP, EPC),
# we number them 1-4 based on run (A=1-2, B=3-4) and replicate (13=odd, 23=even)
# For treatments with 2 samples (V, E), we number them 1-2 based on run.
MOUSE_ID_MAP = {
    # V treatment: 2 mice (one per run)
    "AV3DGELIB": "V_1",
    "BV3DGELIB": "V_2",
    # E treatment: 2 mice (one per run)
    "AE3DGELIB": "E_1",
    "BE3DGELIB": "E_2",
    # EC treatment: 4 mice
    "AEC13DGELIB": "EC_1",
    "AEC23DGELIB": "EC_2",
    "BEC13DGELIB": "EC_3",
    "BEC23DGELIB": "EC_4",
    # EP treatment: 4 mice
    "AEP13DGELIB": "EP_1",
    "AEP23DGELIB": "EP_2",
    "BEP13DGELIB": "EP_3",
    "BEP23DGELIB": "EP_4",
    # EPC treatment: 4 mice
    "AEPC13DGELIB": "EPC_1",
    "AEPC23DGELIB": "EPC_2",
    "BEPC13DGELIB": "EPC_3",
    "BEPC23DGELIB": "EPC_4",
}

def get_mouse_id(sample_name: str) -> str:
    """Get the unique mouse ID for a sample."""
    return MOUSE_ID_MAP.get(sample_name, f"unknown_{sample_name}")


# =============================================================================
# Download Functions
# =============================================================================

def download_file(url: str, dest_path: Path, force: bool = False) -> bool:
    """Download a file from URL to destination path."""
    if dest_path.exists() and not force:
        logger.info(f"File already exists: {dest_path}")
        return True

    logger.info(f"Downloading {url}")
    try:
        with urllib.request.urlopen(url, timeout=300) as response:
            with open(dest_path, 'wb') as f:
                shutil.copyfileobj(response, f)
        logger.info(f"Downloaded to {dest_path}")
        return True
    except Exception as e:
        logger.error(f"Failed to download {url}: {e}")
        return False


def compute_md5(file_path: Path) -> str:
    """Compute MD5 hash of a file."""
    md5 = hashlib.md5()
    with open(file_path, 'rb') as f:
        for chunk in iter(lambda: f.read(8192), b''):
            md5.update(chunk)
    return md5.hexdigest()


def download_geo_files(data_dir: Path, force: bool = False) -> Dict[str, Path]:
    """Download all required GEO files."""
    raw_dir = data_dir / "raw"
    raw_dir.mkdir(parents=True, exist_ok=True)

    downloaded = {}
    for key, filename in GEO_FILES.items():
        url = f"{GEO_FTP_BASE}/{filename}"
        dest_path = raw_dir / filename

        if download_file(url, dest_path, force):
            downloaded[key] = dest_path
            # Log file hash for reproducibility
            md5 = compute_md5(dest_path)
            logger.info(f"  MD5: {md5}")
        else:
            raise RuntimeError(f"Failed to download {filename}")

    return downloaded


# =============================================================================
# Data Loading Functions
# =============================================================================

def load_mtx_gz(mtx_path: Path) -> sp.csr_matrix:
    """Load a gzipped MTX file as sparse matrix."""
    logger.info(f"Loading matrix from {mtx_path}")

    with gzip.open(mtx_path, 'rt') as f:
        # Skip header comments
        line = f.readline()
        while line.startswith('%'):
            line = f.readline()

        # Parse dimensions: rows, cols, nnz
        dims = line.strip().split()
        n_genes, n_cells, nnz = int(dims[0]), int(dims[1]), int(dims[2])
        logger.info(f"  Matrix dimensions: {n_genes} genes x {n_cells} cells, {nnz} nonzeros")

        # Read COO format data
        rows, cols, data = [], [], []
        for line in f:
            parts = line.strip().split()
            rows.append(int(parts[0]) - 1)  # 1-indexed to 0-indexed
            cols.append(int(parts[1]) - 1)
            data.append(float(parts[2]))

    # Create sparse matrix (genes x cells)
    mtx = sp.coo_matrix((data, (rows, cols)), shape=(n_genes, n_cells))
    mtx = mtx.tocsr()

    logger.info(f"  Loaded matrix shape: {mtx.shape}")
    return mtx


def load_tsv_gz(tsv_path: Path, header: bool = False) -> pd.DataFrame:
    """Load a gzipped TSV file."""
    logger.info(f"Loading {tsv_path}")
    df = pd.read_csv(tsv_path, sep='\t', header=0 if header else None, compression='gzip')
    logger.info(f"  Loaded {len(df)} rows")
    return df


def parse_barcode_suffix(barcode: str) -> int:
    """Extract the sample index from a cell barcode.

    Barcodes from 10x aggregation have format: ACGTACGT-N
    where N is the sample index (1-indexed).
    """
    parts = barcode.split('-')
    if len(parts) >= 2:
        try:
            return int(parts[-1])
        except ValueError:
            pass
    return -1


def assign_metadata(barcodes: pd.Series) -> pd.DataFrame:
    """Assign sample, treatment, run, and mouse_id metadata to each cell."""
    logger.info("Assigning cell metadata from barcodes")

    metadata = {
        'barcode': [],
        'sample_idx': [],
        'sample_name': [],
        'treatment': [],
        'sequencing_run': [],
        'mouse_id': [],
    }

    unknown_indices = set()

    for bc in barcodes:
        idx = parse_barcode_suffix(bc)
        metadata['barcode'].append(bc)
        metadata['sample_idx'].append(idx)

        if 1 <= idx <= len(SAMPLE_ORDER_AGGR):
            sample_name = SAMPLE_ORDER_AGGR[idx - 1]
            metadata['sample_name'].append(sample_name)
            metadata['treatment'].append(TREATMENT_MAP[sample_name])
            metadata['sequencing_run'].append(RUN_MAP[sample_name])
            metadata['mouse_id'].append(get_mouse_id(sample_name))
        else:
            unknown_indices.add(idx)
            metadata['sample_name'].append(f"unknown_{idx}")
            metadata['treatment'].append("unknown")
            metadata['sequencing_run'].append("unknown")
            metadata['mouse_id'].append(f"unknown_{idx}")

    if unknown_indices:
        logger.warning(f"Found cells with unknown sample indices: {sorted(unknown_indices)}")

    df = pd.DataFrame(metadata)
    df.index = df['barcode']

    # Log distribution
    logger.info("Cell counts by treatment:")
    for treatment, count in df['treatment'].value_counts().sort_index().items():
        logger.info(f"  {treatment}: {count}")

    logger.info("Cell counts by mouse:")
    for mouse, count in df['mouse_id'].value_counts().sort_index().items():
        logger.info(f"  {mouse}: {count}")

    return df


# =============================================================================
# AnnData Creation
# =============================================================================

def create_anndata(
    mtx: sp.csr_matrix,
    barcodes: pd.DataFrame,
    features: pd.DataFrame,
    metadata: pd.DataFrame
) -> ad.AnnData:
    """Create AnnData object with proper orientation (cells x genes)."""
    logger.info("Creating AnnData object")

    # Transpose matrix: genes x cells -> cells x genes
    X = mtx.T.tocsr()
    logger.info(f"  Matrix shape after transpose: {X.shape}")

    # Create obs (cell metadata)
    obs = metadata.copy()
    obs.index = barcodes.iloc[:, 0].values

    # Create var (gene metadata)
    var = pd.DataFrame(index=features.iloc[:, 1].values)  # Gene symbols
    var['gene_id'] = features.iloc[:, 0].values  # Ensembl IDs
    if features.shape[1] > 2:
        var['feature_type'] = features.iloc[:, 2].values

    # Create AnnData
    adata = ad.AnnData(X=X, obs=obs, var=var)

    # Handle duplicate gene names (some genes have multiple entries)
    n_dups = adata.var_names.duplicated().sum()
    if n_dups > 0:
        logger.info(f"  Making {n_dups} duplicate gene names unique")
        adata.var_names_make_unique()

    # Store raw counts layer
    adata.layers['counts'] = adata.X.copy()

    # Add metadata
    adata.uns['data_source'] = {
        'geo_accession': 'GSE166321',
        'publication': 'Sidiropoulos et al. (2022) Cancer Immunol Res',
        'doi': '10.1158/2326-6066.CIR-21-0170',
        'download_date': datetime.now().isoformat(),
        'pipeline_version': '1.0.0',
    }

    logger.info(f"  Created AnnData: {adata.shape[0]} cells x {adata.shape[1]} genes")
    return adata


# =============================================================================
# Validation
# =============================================================================

def validate_anndata(adata: ad.AnnData) -> Dict:
    """Run validation checks on the AnnData object."""
    logger.info("Running validation checks")

    validation = {
        'n_cells': adata.shape[0],
        'n_genes': adata.shape[1],
        'checks': {},
        'warnings': [],
    }

    # Check 1: Expected number of samples (16 from aggregated)
    n_samples = adata.obs['sample_name'].nunique()
    validation['n_samples'] = n_samples
    validation['checks']['expected_samples'] = n_samples == 16
    if n_samples != 16:
        validation['warnings'].append(f"Expected 16 samples, found {n_samples}")

    # Check 2: Expected treatment groups
    treatments = set(adata.obs['treatment'].unique())
    expected_treatments = {'V', 'E', 'EC', 'EP', 'EPC'}
    validation['checks']['expected_treatments'] = treatments == expected_treatments
    if treatments != expected_treatments:
        validation['warnings'].append(f"Treatment mismatch: {treatments} vs {expected_treatments}")

    # Check 3: No unknown samples
    n_unknown = (adata.obs['treatment'] == 'unknown').sum()
    validation['n_unknown_cells'] = n_unknown
    validation['checks']['no_unknown_cells'] = n_unknown == 0
    if n_unknown > 0:
        validation['warnings'].append(f"Found {n_unknown} cells with unknown treatment")

    # Check 4: Sparse matrix integrity
    validation['checks']['sparse_valid'] = sp.issparse(adata.X)
    validation['total_counts'] = float(adata.X.sum())
    validation['mean_counts_per_cell'] = float(adata.X.sum(axis=1).mean())
    validation['mean_genes_per_cell'] = float((adata.X > 0).sum(axis=1).mean())

    # Check 5: Cell counts per treatment (should be roughly balanced)
    cells_per_treatment = adata.obs['treatment'].value_counts().to_dict()
    validation['cells_per_treatment'] = cells_per_treatment

    # Check 6: Cell counts per mouse
    cells_per_mouse = adata.obs['mouse_id'].value_counts().to_dict()
    validation['cells_per_mouse'] = cells_per_mouse

    # Check 7: Expected number of mice per treatment
    # V and E have 2 mice each; EC, EP, EPC have 4 mice each = 16 total
    n_mice = adata.obs['mouse_id'].nunique()
    validation['n_mice'] = n_mice
    validation['checks']['expected_mice'] = n_mice == 16
    if n_mice != 16:
        validation['warnings'].append(f"Expected 16 mice, found {n_mice}")

    # Check 8: Verify mice per treatment
    mice_per_treatment = adata.obs.groupby('treatment')['mouse_id'].nunique().to_dict()
    validation['mice_per_treatment'] = mice_per_treatment
    expected_mice_per_treatment = {'V': 2, 'E': 2, 'EC': 4, 'EP': 4, 'EPC': 4}
    validation['checks']['mice_per_treatment_correct'] = mice_per_treatment == expected_mice_per_treatment
    if mice_per_treatment != expected_mice_per_treatment:
        validation['warnings'].append(f"Mice per treatment mismatch: {mice_per_treatment}")

    # Log results
    logger.info("Validation results:")
    for check, passed in validation['checks'].items():
        status = "PASS" if passed else "FAIL"
        logger.info(f"  {check}: {status}")

    if validation['warnings']:
        logger.warning("Validation warnings:")
        for warning in validation['warnings']:
            logger.warning(f"  {warning}")

    return validation


# =============================================================================
# Main Pipeline
# =============================================================================

def run_pipeline(
    data_dir: Path,
    output_path: Optional[Path] = None,
    force_download: bool = False
) -> Tuple[ad.AnnData, Dict]:
    """Run the complete data ingestion pipeline."""
    logger.info("=" * 60)
    logger.info("GSE166321 Data Ingestion Pipeline")
    logger.info("=" * 60)

    # Step 1: Download files
    logger.info("\n[Step 1/5] Downloading GEO files...")
    files = download_geo_files(data_dir, force=force_download)

    # Step 2: Load data
    logger.info("\n[Step 2/5] Loading count matrix and annotations...")
    mtx = load_mtx_gz(files['matrix'])
    barcodes = load_tsv_gz(files['barcodes'])
    features = load_tsv_gz(files['features'])

    # Step 3: Assign metadata
    logger.info("\n[Step 3/5] Reconstructing cell metadata...")
    metadata = assign_metadata(barcodes.iloc[:, 0])

    # Step 4: Create AnnData
    logger.info("\n[Step 4/5] Creating AnnData object...")
    adata = create_anndata(mtx, barcodes, features, metadata)

    # Step 5: Validate
    logger.info("\n[Step 5/5] Validating data...")
    validation = validate_anndata(adata)

    # Save output
    if output_path is None:
        output_path = data_dir / "processed" / "GSE166321_raw.h5ad"
    output_path.parent.mkdir(parents=True, exist_ok=True)

    logger.info(f"\nSaving AnnData to {output_path}")
    adata.write_h5ad(output_path)
    logger.info(f"  File size: {output_path.stat().st_size / 1024 / 1024:.1f} MB")

    logger.info("\n" + "=" * 60)
    logger.info("Pipeline completed successfully")
    logger.info("=" * 60)

    return adata, validation


if __name__ == "__main__":
    # Default paths
    script_dir = Path(__file__).parent
    project_dir = script_dir.parent
    data_dir = project_dir / "data"

    # Run pipeline
    adata, validation = run_pipeline(data_dir)

    # Print summary
    print("\n" + "=" * 60)
    print("SUMMARY")
    print("=" * 60)
    print(f"Total cells: {validation['n_cells']:,}")
    print(f"Total genes: {validation['n_genes']:,}")
    print(f"Samples: {validation['n_samples']}")
    print(f"\nCells per treatment:")
    for treatment, count in sorted(validation['cells_per_treatment'].items()):
        print(f"  {treatment}: {count:,}")
    print(f"\nCells per mouse:")
    for mouse, count in sorted(validation['cells_per_mouse'].items()):
        print(f"  {mouse}: {count:,}")
