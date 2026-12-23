"""Generate a tiny synthetic AnnData fixture for testing expression tools."""

import numpy as np
import scipy.sparse as sp
import anndata as ad
from pathlib import Path


def create_test_adata(output_path: Path | str = None) -> ad.AnnData:
    """Create a small synthetic AnnData with realistic structure.

    Creates a dataset with:
    - 100 cells across 4 samples (25 cells each)
    - 50 genes
    - 3 cell types
    - Metadata: sample_id, mouse_id, treatment_group, batch, cell_type, total_counts
    """
    np.random.seed(42)

    n_cells = 100
    n_genes = 50
    n_samples = 4
    cells_per_sample = n_cells // n_samples

    # Sample metadata
    samples = [
        {"sample_id": "S001", "mouse_id": "M001", "treatment_group": "E", "batch": "A"},
        {"sample_id": "S002", "mouse_id": "M002", "treatment_group": "E", "batch": "A"},
        {"sample_id": "S003", "mouse_id": "M003", "treatment_group": "EP", "batch": "B"},
        {"sample_id": "S004", "mouse_id": "M004", "treatment_group": "EP", "batch": "B"},
    ]

    cell_types = ["Myeloid", "T_cell", "B_cell"]
    genes = [f"Gene_{i:03d}" for i in range(1, n_genes + 1)]

    # Create sparse count matrix (realistic scRNA-seq: ~10% non-zero)
    density = 0.10
    counts = sp.random(n_cells, n_genes, density=density, format="csr", dtype=np.float32)
    counts.data = np.round(np.abs(counts.data) * 100).astype(np.float32)

    # Build observation metadata
    obs_data = {
        "cell_id": [f"cell_{i:04d}" for i in range(n_cells)],
        "sample_id": [],
        "mouse_id": [],
        "treatment_group": [],
        "batch": [],
        "cell_type": [],
        "total_counts": [],
    }

    for i, sample in enumerate(samples):
        start_idx = i * cells_per_sample
        end_idx = (i + 1) * cells_per_sample

        for j in range(cells_per_sample):
            cell_idx = start_idx + j
            obs_data["sample_id"].append(sample["sample_id"])
            obs_data["mouse_id"].append(sample["mouse_id"])
            obs_data["treatment_group"].append(sample["treatment_group"])
            obs_data["batch"].append(sample["batch"])
            obs_data["cell_type"].append(cell_types[j % len(cell_types)])
            obs_data["total_counts"].append(float(counts[cell_idx].sum()))

    # Create AnnData
    import pandas as pd
    obs = pd.DataFrame(obs_data)
    obs.index = obs["cell_id"]
    obs = obs.drop(columns=["cell_id"])

    var = pd.DataFrame({"gene_name": genes}, index=genes)

    adata = ad.AnnData(X=counts, obs=obs, var=var)

    # Add uns metadata
    adata.uns["dataset_version"] = "test_v1.0"
    adata.uns["created_by"] = "create_test_adata.py"

    if output_path:
        output_path = Path(output_path)
        adata.write_h5ad(output_path, compression="gzip")
        print(f"Wrote test AnnData to {output_path}")
        print(f"  Shape: {adata.shape}")
        print(f"  Samples: {adata.obs['sample_id'].unique().tolist()}")
        print(f"  Cell types: {adata.obs['cell_type'].unique().tolist()}")
        print(f"  Genes: {len(adata.var_names)}")

    return adata


if __name__ == "__main__":
    output = Path(__file__).parent / "test_expression.h5ad"
    create_test_adata(output)
