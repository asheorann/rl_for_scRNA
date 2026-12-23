#!/usr/bin/env python3
"""
Cell Type Annotation for GSE166321
==================================
Annotates broad cell types using canonical marker genes from the published analysis.

This script provides defensible broad annotations (Cancer, Myeloid, Lymphoid, CAF)
rather than attempting to reproduce fine-grained subclusters from the publication.

Marker genes are from:
- 3_monocle3CDS_annotations&pseudotime.R (GitHub repository)
- Sidiropoulos et al. (2022) Cancer Immunol Res

Strategy:
1. Load the raw AnnData
2. Standard preprocessing (normalize, log-transform, HVG selection)
3. Dimensionality reduction (PCA, neighbors, UMAP)
4. Leiden clustering
5. Annotate clusters based on marker gene expression
"""

import logging
from pathlib import Path
from typing import Dict, List, Tuple
from datetime import datetime

import numpy as np
import pandas as pd
import scanpy as sc
import anndata as ad

logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')
logger = logging.getLogger(__name__)

# =============================================================================
# Marker Genes from Published Analysis
# =============================================================================

# Canonical markers for broad cell type identification
# Source: 3_monocle3CDS_annotations&pseudotime.R

BROAD_MARKERS = {
    # Cancer/Epithelial cells
    'Cancer': ['Epcam', 'Krt8', 'Krt18', 'Krt19', 'Erbb2'],  # HER2 = Erbb2 in mouse

    # Myeloid cells (MDSCs, Macrophages, Monocytes, DCs)
    'Myeloid': [
        'Itgam',   # CD11b - pan-myeloid
        'Cd68',    # Macrophage marker
        'Adgre1',  # F4/80 - macrophage
        'Ly6g',    # Neutrophils/G-MDSCs
        'Ly6c1',   # Monocytes/M-MDSCs
        'Ly6c2',   # Monocytes/M-MDSCs
        'Csf1r',   # Macrophage marker
        'Mertk',   # Macrophage marker
    ],

    # Lymphoid cells (T cells, B cells, NK cells)
    'Lymphoid': [
        'Cd3e',    # Pan T cell
        'Cd3d',    # Pan T cell
        'Cd8a',    # Cytotoxic T
        'Cd4',     # Helper T
        'Foxp3',   # Tregs
        'Cd19',    # B cells
        'Cd79a',   # B cells
        'Cd79b',   # B cells
        'Ncr1',    # NK cells (NKp46)
        'Nkg7',    # NK/cytotoxic
    ],

    # Cancer-Associated Fibroblasts (CAFs)
    'CAF': [
        'Col1a1',  # Collagen
        'Col1a2',  # Collagen
        'Acta2',   # alpha-SMA
        'Fap',     # FAP
        'Pdgfra',  # Fibroblast marker
        'Pdgfrb',  # Fibroblast marker
        'Vim',     # Vimentin
    ],

    # Endothelial cells
    'Endothelial': [
        'Pecam1',  # CD31
        'Cdh5',    # VE-cadherin
        'Vwf',     # von Willebrand factor
    ],
}

# More specific myeloid subtype markers (for optional refinement)
MYELOID_SUBTYPE_MARKERS = {
    'G-MDSC': ['Ly6g', 'S100a8', 'S100a9'],
    'M-MDSC': ['Ly6c1', 'Ly6c2', 'Ccr2'],
    'Macrophage_M1': ['Nos2', 'Il1b', 'Tnf', 'Cd86'],
    'Macrophage_M2': ['Mrc1', 'Arg1', 'Cd163', 'Retnla'],
    'DC': ['Itgax', 'H2-Ab1', 'Cd74', 'Flt3'],
    'Monocyte': ['Ccr2', 'Cx3cr1'],
}

# Lymphoid subtype markers
LYMPHOID_SUBTYPE_MARKERS = {
    'CD8_T': ['Cd8a', 'Cd8b1', 'Gzma', 'Gzmb', 'Prf1'],
    'CD4_T': ['Cd4', 'Il7r'],
    'Treg': ['Foxp3', 'Il2ra', 'Ctla4'],
    'B_cell': ['Cd19', 'Cd79a', 'Ms4a1'],
    'NK': ['Ncr1', 'Klrb1c', 'Nkg7'],
}


def check_markers_in_adata(adata: ad.AnnData, markers: Dict[str, List[str]]) -> Dict[str, List[str]]:
    """Check which markers are present in the dataset."""
    present_markers = {}
    missing_markers = {}

    for cell_type, genes in markers.items():
        present = [g for g in genes if g in adata.var_names]
        missing = [g for g in genes if g not in adata.var_names]

        present_markers[cell_type] = present
        if missing:
            missing_markers[cell_type] = missing

    # Log results
    logger.info("Marker gene availability:")
    for cell_type, genes in present_markers.items():
        n_present = len(genes)
        n_total = len(markers[cell_type])
        logger.info(f"  {cell_type}: {n_present}/{n_total} markers found")

    if missing_markers:
        logger.warning("Missing markers (may use different gene symbols):")
        for cell_type, genes in missing_markers.items():
            logger.warning(f"  {cell_type}: {genes}")

    return present_markers


def preprocess_for_clustering(adata: ad.AnnData) -> ad.AnnData:
    """Standard preprocessing pipeline for clustering."""
    logger.info("Preprocessing for clustering...")

    # Work on a copy
    adata = adata.copy()

    # Basic QC metrics
    sc.pp.calculate_qc_metrics(adata, percent_top=None, log1p=False, inplace=True)

    # Filter low-quality cells (if not already done)
    logger.info(f"  Initial cells: {adata.n_obs}")

    # Normalize
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)

    # Store normalized counts for marker visualization
    adata.raw = adata

    # Find highly variable genes
    sc.pp.highly_variable_genes(adata, n_top_genes=3000)
    logger.info(f"  Highly variable genes: {adata.var['highly_variable'].sum()}")

    # Scale
    sc.pp.scale(adata, max_value=10)

    # PCA
    sc.tl.pca(adata, n_comps=50)

    # Neighbors
    sc.pp.neighbors(adata, n_neighbors=15, n_pcs=30)

    # UMAP
    sc.tl.umap(adata)

    # Clustering
    sc.tl.leiden(adata, resolution=0.5)
    logger.info(f"  Found {adata.obs['leiden'].nunique()} clusters")

    return adata


def score_cell_types(adata: ad.AnnData, markers: Dict[str, List[str]]) -> pd.DataFrame:
    """Score each cell for each cell type based on marker expression."""
    logger.info("Scoring cells for each cell type...")

    # Use raw (normalized) data for scoring
    adata_raw = adata.raw.to_adata() if adata.raw else adata

    scores = {}
    for cell_type, genes in markers.items():
        # Filter to available genes
        available_genes = [g for g in genes if g in adata_raw.var_names]
        if not available_genes:
            logger.warning(f"No markers available for {cell_type}")
            scores[cell_type] = np.zeros(adata.n_obs)
            continue

        # Calculate mean expression of markers
        gene_idx = [adata_raw.var_names.get_loc(g) for g in available_genes]
        expr = adata_raw.X[:, gene_idx]
        if hasattr(expr, 'toarray'):
            expr = expr.toarray()
        scores[cell_type] = expr.mean(axis=1)

    return pd.DataFrame(scores, index=adata.obs_names)


def assign_broad_cell_types(
    adata: ad.AnnData,
    scores: pd.DataFrame,
    min_score_diff: float = 0.1
) -> pd.Series:
    """Assign each cell to a broad cell type based on highest score."""
    logger.info("Assigning broad cell types...")

    # Find the cell type with highest score for each cell
    cell_types = scores.idxmax(axis=1)
    max_scores = scores.max(axis=1)

    # Mark cells with low scores as "Unknown"
    # (All scores below threshold)
    low_score_mask = max_scores < min_score_diff
    cell_types[low_score_mask] = "Unknown"

    # Log distribution
    logger.info("Cell type distribution:")
    for ct, count in cell_types.value_counts().sort_index().items():
        logger.info(f"  {ct}: {count} ({100*count/len(cell_types):.1f}%)")

    return cell_types


def annotate_clusters(
    adata: ad.AnnData,
    markers: Dict[str, List[str]],
    min_fraction: float = 0.3
) -> Dict[str, str]:
    """Annotate clusters based on majority cell type."""
    logger.info("Annotating clusters by majority cell type...")

    # Score cells
    scores = score_cell_types(adata, markers)

    # Get per-cell assignments
    cell_types = assign_broad_cell_types(adata, scores)

    # Determine cluster annotations
    cluster_annotations = {}
    for cluster in adata.obs['leiden'].unique():
        cluster_mask = adata.obs['leiden'] == cluster
        cluster_cell_types = cell_types[cluster_mask]

        # Get majority cell type
        counts = cluster_cell_types.value_counts()
        majority_type = counts.index[0]
        majority_fraction = counts.iloc[0] / len(cluster_cell_types)

        if majority_fraction >= min_fraction and majority_type != "Unknown":
            cluster_annotations[cluster] = majority_type
        else:
            # Use score-based assignment for the cluster
            cluster_scores = scores.loc[cluster_mask].mean()
            cluster_annotations[cluster] = cluster_scores.idxmax()

        logger.info(f"  Cluster {cluster}: {cluster_annotations[cluster]} "
                   f"({majority_fraction:.1%} majority)")

    return cluster_annotations


def run_annotation_pipeline(
    input_path: Path,
    output_path: Path = None
) -> ad.AnnData:
    """Run the full annotation pipeline."""
    logger.info("=" * 60)
    logger.info("Cell Type Annotation Pipeline")
    logger.info("=" * 60)

    # Load data
    logger.info(f"\nLoading data from {input_path}")
    adata = sc.read_h5ad(input_path)
    logger.info(f"  Loaded {adata.n_obs} cells x {adata.n_vars} genes")

    # Check marker availability
    logger.info("\nChecking marker gene availability...")
    present_markers = check_markers_in_adata(adata, BROAD_MARKERS)

    # Preprocess
    logger.info("\nPreprocessing...")
    adata_processed = preprocess_for_clustering(adata)

    # Score and annotate
    logger.info("\nAnnotating cell types...")
    scores = score_cell_types(adata_processed, present_markers)

    # Add scores to adata
    for ct in scores.columns:
        adata_processed.obs[f'score_{ct}'] = scores[ct].values

    # Cluster-level annotation
    cluster_annotations = annotate_clusters(adata_processed, present_markers)

    # Add annotations
    adata_processed.obs['cell_type_broad'] = adata_processed.obs['leiden'].map(cluster_annotations)

    # Also add per-cell highest-scoring type
    cell_types = assign_broad_cell_types(adata_processed, scores)
    adata_processed.obs['cell_type_score'] = cell_types.values

    # Copy key annotations back to original adata
    adata.obs['leiden'] = adata_processed.obs['leiden']
    adata.obs['cell_type_broad'] = adata_processed.obs['cell_type_broad']
    adata.obs['cell_type_score'] = adata_processed.obs['cell_type_score']
    for ct in scores.columns:
        adata.obs[f'score_{ct}'] = scores[ct].values

    # Copy UMAP coordinates
    adata.obsm['X_pca'] = adata_processed.obsm['X_pca']
    adata.obsm['X_umap'] = adata_processed.obsm['X_umap']

    # Add annotation metadata
    adata.uns['cell_type_annotation'] = {
        'method': 'marker_score_clustering',
        'markers_used': present_markers,
        'date': datetime.now().isoformat(),
        'note': 'Broad cell types based on canonical markers from Sidiropoulos et al. 2022',
    }

    # Log final distribution
    logger.info("\nFinal cell type distribution:")
    for ct, count in adata.obs['cell_type_broad'].value_counts().sort_index().items():
        logger.info(f"  {ct}: {count} ({100*count/adata.n_obs:.1f}%)")

    # By treatment
    logger.info("\nCell type distribution by treatment:")
    ct_by_treatment = pd.crosstab(
        adata.obs['treatment'],
        adata.obs['cell_type_broad'],
        normalize='index'
    ) * 100
    logger.info(ct_by_treatment.round(1).to_string())

    # Save
    if output_path:
        logger.info(f"\nSaving annotated data to {output_path}")
        adata.write_h5ad(output_path)
        logger.info(f"  File size: {output_path.stat().st_size / 1024 / 1024:.1f} MB")

    logger.info("\n" + "=" * 60)
    logger.info("Annotation complete")
    logger.info("=" * 60)

    return adata


if __name__ == "__main__":
    # Paths
    script_dir = Path(__file__).parent
    project_dir = script_dir.parent
    data_dir = project_dir / "data"

    input_path = data_dir / "processed" / "GSE166321_raw.h5ad"
    output_path = data_dir / "processed" / "GSE166321_annotated.h5ad"

    # Run pipeline
    adata = run_annotation_pipeline(input_path, output_path)

    # Print summary
    print("\n" + "=" * 60)
    print("ANNOTATION SUMMARY")
    print("=" * 60)
    print(f"\nTotal cells: {adata.n_obs:,}")
    print(f"\nCell type distribution:")
    for ct, count in adata.obs['cell_type_broad'].value_counts().sort_index().items():
        print(f"  {ct}: {count:,} ({100*count/adata.n_obs:.1f}%)")
