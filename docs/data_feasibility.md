# GSE166321 Data Feasibility Assessment

**Dataset**: GSE166321 (Sidiropoulos et al., 2022)
**Publication**: "Entinostat Decreases Immune Suppression to Promote Antitumor Responses in a HER2+ Breast Tumor Microenvironment"
**Journal**: Cancer Immunology Research, Volume 10, Issue 5, May 2022
**Assessment Date**: 2026-12-22
**Status**: DATA SUCCESSFULLY INGESTED

---

## Executive Summary

GSE166321 has been successfully downloaded and processed into analysis-ready AnnData objects. The complete dataset contains **68,152 cells** across **20 mice** in **5 treatment groups**, with validated metadata mapping. Cell-type annotations are not pre-computed but can be derived using published marker genes.

**Output files**:
- `data/processed/GSE166321_raw.h5ad` (2.66 GB) - 16 aggregate samples, 57,029 cells
- `data/processed/GSE166321_pilot.h5ad` - 4 pilot samples, 11,123 cells
- `data/processed/sample_metadata.csv` - Combined 20-sample metadata with stable IDs

---

## 1. Data Ingestion Results

### Successfully Downloaded Files

| File | MD5 Checksum | Size |
|------|--------------|------|
| `GSE166321_aggrmatrix.mtx.gz` | `6abaeee543345101c520294c45ee601f` | 419 MB |
| `GSE166321_aggrbarcodes.tsv.gz` | `5ac0289267db2fbf8abb07218be0f99b` | 291 KB |
| `GSE166321_aggrfeatures.tsv.gz` | `aee7b6f2cf83ee113b1d6f5f070915a7` | 245 KB |

### Processed AnnData Statistics

| Metric | Value |
|--------|-------|
| Total cells | 57,029 |
| Total genes | 27,998 |
| Nonzero entries | 115,750,807 |
| Sparsity | 92.8% |
| Duplicate gene names (made unique) | 65 |

---

## 2. Sample and Metadata Mapping

### Verified Barcode-to-Sample Mapping

The aggregated matrix uses barcode suffixes `-1` through `-16` corresponding to 16 tumor samples from two sequencing runs:

| Suffix | Sample Name | Treatment | Sequencing Run | Mouse ID |
|--------|-------------|-----------|----------------|----------|
| -1 | AE3DGELIB | E | A | E_1 |
| -2 | AEC13DGELIB | EC | A | EC_1 |
| -3 | AEC23DGELIB | EC | A | EC_2 |
| -4 | AEP13DGELIB | EP | A | EP_1 |
| -5 | AEP23DGELIB | EP | A | EP_2 |
| -6 | AEPC13DGELIB | EPC | A | EPC_1 |
| -7 | AEPC23DGELIB | EPC | A | EPC_2 |
| -8 | AV3DGELIB | V | A | V_1 |
| -9 | BE3DGELIB | E | B | E_2 |
| -10 | BEC13DGELIB | EC | B | EC_3 |
| -11 | BEC23DGELIB | EC | B | EC_4 |
| -12 | BEP13DGELIB | EP | B | EP_3 |
| -13 | BEP23DGELIB | EP | B | EP_4 |
| -14 | BEPC13DGELIB | EPC | B | EPC_3 |
| -15 | BEPC23DGELIB | EPC | B | EPC_4 |
| -16 | BV3DGELIB | V | B | V_2 |

### Treatment Groups (Including Pilot Samples)

| Code | Full Name | N Mice | Description |
|------|-----------|--------|-------------|
| V | Vehicle | 4 | Control (methylcellulose) - 2 aggregate + 2 pilot |
| E | Entinostat | 4 | HDAC inhibitor alone - 2 aggregate + 2 pilot |
| EC | Entinostat + anti-CTLA-4 | 4 | Dual therapy |
| EP | Entinostat + anti-PD-1 | 4 | Dual therapy |
| EPC | Entinostat + anti-PD-1 + anti-CTLA-4 | 4 | Triple combination |

---

## 3. Validated Cell Counts

### Cells per Treatment (All Validation Checks PASSED)

| Treatment | Cell Count | Percentage |
|-----------|------------|------------|
| V | 8,353 | 14.6% |
| E | 5,050 | 8.9% |
| EC | 12,894 | 22.6% |
| EP | 14,570 | 25.5% |
| EPC | 16,162 | 28.3% |
| **Total** | **57,029** | **100%** |

### Cells per Mouse (Biological Replicate)

| Mouse ID | Cells | | Mouse ID | Cells |
|----------|-------|-|----------|-------|
| V_1 | 4,443 | | EP_1 | 4,145 |
| V_2 | 3,910 | | EP_2 | 2,970 |
| E_1 | 2,176 | | EP_3 | 4,092 |
| E_2 | 2,874 | | EP_4 | 3,363 |
| EC_1 | 3,665 | | EPC_1 | 3,223 |
| EC_2 | 2,899 | | EPC_2 | 5,294 |
| EC_3 | 3,000 | | EPC_3 | 4,465 |
| EC_4 | 3,330 | | EPC_4 | 3,180 |

---

## 4. Cell-Type Annotation Status

### Current Status: NOT YET ANNOTATED

The raw AnnData contains count matrices and sample metadata but no cell-type labels.

### Annotation Options

**Option A: Marker-based Annotation (Recommended)**

Script available at `scripts/annotate_celltypes.py` using canonical markers from the publication:

| Cell Type | Marker Genes |
|-----------|--------------|
| Cancer | Epcam, Krt8, Krt18, Krt19, Erbb2 |
| Myeloid | Itgam, Cd68, Adgre1, Ly6g, Ly6c1, Ly6c2, Csf1r, Mertk |
| Lymphoid | Cd3e, Cd3d, Cd8a, Cd4, Foxp3, Cd19, Cd79a, Cd79b, Ncr1, Nkg7 |
| CAF | Col1a1, Col1a2, Acta2, Fap, Pdgfra, Pdgfrb, Vim |
| Endothelial | Pecam1, Cdh5, Vwf |

All markers confirmed present in the dataset.

**Note**: Full annotation pipeline requires >16GB RAM due to dataset size. Consider:
- Using a high-memory machine
- Subsetting to specific cell populations
- Downsampling before clustering

**Option B: Obtain Published Annotations**
- Contact authors for pre-computed Monocle3 CDS objects
- Check Supplementary Table S1 from [PMC9064912](https://pmc.ncbi.nlm.nih.gov/articles/PMC9064912/)

---

## 5. Data Quality Validation

### All Checks PASSED

| Check | Status | Details |
|-------|--------|---------|
| Expected samples (16) | ✓ PASS | 16 unique sample names |
| Expected treatments (5) | ✓ PASS | V, E, EC, EP, EPC |
| No unknown cells | ✓ PASS | 0 cells with unmapped barcodes |
| Sparse matrix valid | ✓ PASS | CSR format, 115.7M nonzeros |
| Expected mice (16) | ✓ PASS | 16 unique mouse IDs |
| Mice per treatment correct | ✓ PASS | V:2, E:2, EC:4, EP:4, EPC:4 |

---

## 6. Pilot Sample Integration

### Successfully Integrated Pilot Samples

| Sample | GSM ID | Treatment | Cells | Mouse ID |
|--------|--------|-----------|-------|----------|
| wtile1 | GSM5068516 | E | 2,938 | E_3 |
| wtile2 | GSM5068517 | E | 2,213 | E_4 |
| wtilv1 | GSM5068518 | V | 1,503 | V_3 |
| wtilv2 | GSM5068519 | V | 4,469 | V_4 |
| **Total** | | | **11,123** | |

### Combined Dataset Statistics

| Metric | Aggregate | Pilot | Combined |
|--------|-----------|-------|----------|
| Cells | 57,029 | 11,123 | 68,152 |
| Mice | 16 | 4 | 20 |
| Genes | 27,998 | 27,998 | 27,998 |

### Treatment × Batch Distribution (20 Mice)

| Treatment | Batch A | Batch B | Pilot | Total |
|-----------|---------|---------|-------|-------|
| V | 1 | 1 | 2 | 4 |
| E | 1 | 1 | 2 | 4 |
| EC | 2 | 2 | 0 | 4 |
| EP | 2 | 2 | 0 | 4 |
| EPC | 2 | 2 | 0 | 4 |
| **Total** | 8 | 8 | 4 | **20** |

### Validation Results

| Check | Status | Details |
|-------|--------|---------|
| Expected mice (20) | ✓ PASS | 20 unique mouse IDs |
| Mice per treatment (4 each) | ✓ PASS | V:4, E:4, EC:4, EP:4, EPC:4 |
| Gene features match | ✓ PASS | Same 27,998 genes across all samples |

### Known Limitation

**Pilot mouse identity cannot be verified from public data.** The pilot samples (wtile1, wtile2, wtilv1, wtilv2) are assigned mouse IDs E_3, E_4, V_3, V_4 based on treatment group only. The GEO metadata does not include individual mouse identifiers for these samples.

---

## 7. File Locations and Provenance

### Project Structure

```
~/projects/rl_for_scRNA/
├── data/
│   ├── raw/                              # Downloaded GEO files
│   │   ├── GSE166321_aggrmatrix.mtx.gz
│   │   ├── GSE166321_aggrbarcodes.tsv.gz
│   │   ├── GSE166321_aggrfeatures.tsv.gz
│   │   └── pilot_samples/                # Extracted pilot sample files
│   │       ├── GSM5068516_wtile1_*.gz
│   │       ├── GSM5068517_wtile2_*.gz
│   │       ├── GSM5068518_wtilv1_*.gz
│   │       └── GSM5068519_wtilv2_*.gz
│   └── processed/
│       ├── GSE166321_raw.h5ad            # Aggregate AnnData (2.66 GB, 57,029 cells)
│       ├── GSE166321_pilot.h5ad          # Pilot AnnData (11,123 cells)
│       ├── sample_metadata.csv           # Combined 20-sample metadata
│       └── treatment_batch_table.csv     # Treatment × batch cross-tabulation
├── scripts/
│   ├── ingest_gse166321.py               # Aggregate data ingestion pipeline
│   ├── ingest_pilot_samples.py           # Pilot sample ingestion pipeline
│   ├── audit_lightweight.py              # Data integrity verification
│   └── annotate_celltypes.py             # Cell type annotation pipeline
└── docs/
    ├── data_feasibility.md               # This document
    ├── audit_results.json                # Data integrity audit results
    ├── pilot_validation.json             # Pilot sample validation results
    └── pilot_provenance.json             # Pilot sample provenance records
```

### AnnData Object Contents

```python
# Load with:
import scanpy as sc
adata = sc.read_h5ad('data/processed/GSE166321_raw.h5ad')

# Contents:
adata.X                    # Sparse count matrix (57029 x 27998)
adata.layers['counts']     # Raw counts backup
adata.obs                  # Cell metadata:
                           #   - barcode, sample_idx, sample_name
                           #   - treatment, sequencing_run, mouse_id
adata.var                  # Gene metadata:
                           #   - gene_id (Ensembl), feature_type
adata.uns['data_source']   # Provenance metadata
```

---

## 8. Unresolved Issues

### Resolved from Initial Assessment

| Issue | Resolution |
|-------|------------|
| Barcode-to-sample mapping | ✓ Fully reconstructed and validated |
| Cell count discrepancy | ✓ 57,029 cells in aggregated matrix (pre-QC) |
| Pilot samples | ✓ Confirmed NOT in aggregated matrix (separate files) |

### Remaining Issues

1. **Cell-type annotations not included**
   - Must be generated via marker-based clustering
   - Memory-intensive (~16GB+ RAM required)
   - Script provided but not yet executed

2. **Pilot samples integrated** ✓ RESOLVED
   - The 4 pilot samples (wtile1, wtile2, wtilv1, wtilv2) have been loaded from `GSE166321_RAW.tar`
   - Stored separately in `data/processed/GSE166321_pilot.h5ad` (11,123 cells)
   - Combined sample metadata exported to `data/processed/sample_metadata.csv`
   - **Limitation**: Pilot mouse identity (E_3, E_4, V_3, V_4) assigned by treatment only; individual mouse identity cannot be verified from public data

3. **QC filtering not applied**
   - Aggregate file has raw counts (57,029 cells)
   - Pilot file has raw counts (11,123 cells)
   - Published pipeline filters to ~54,636 cells
   - User should apply QC based on use case

---

## 9. Recommended Usage

### For RL Environment Development

```python
import scanpy as sc

# Load data
adata = sc.read_h5ad('data/processed/GSE166321_raw.h5ad')

# Apply QC filters (optional, based on published parameters)
sc.pp.calculate_qc_metrics(adata, percent_top=None, inplace=True)
adata = adata[adata.obs['n_genes_by_counts'] >= 200]
adata = adata[adata.obs['n_genes_by_counts'] < 8000]

# Access metadata for RL states
treatment = adata.obs['treatment']       # Treatment condition
mouse_id = adata.obs['mouse_id']         # Biological replicate
run = adata.obs['sequencing_run']        # Batch variable

# Subset by treatment for counterfactual analysis
adata_control = adata[adata.obs['treatment'] == 'V']
adata_treated = adata[adata.obs['treatment'].isin(['E', 'EC', 'EP', 'EPC'])]
```

### Biological Replicate Structure

The dataset preserves biological replicates well:
- **Leave-one-mouse-out**: Valid for V, E (n=2 each) or EC, EP, EPC (n=4 each)
- **Batch correction**: Sequencing runs A and B are balanced across treatments
- **Treatment effect estimation**: 4 replicates per immunotherapy combination

---

## 10. Data Integrity Audit

**Audit Date**: 2026-12-22
**Audit Script**: `scripts/audit_lightweight.py`
**Full Results**: `docs/audit_results.json`

### Source File Immutability

The original GEO files remain unmodified. MD5 checksums for verification:

| File | MD5 Checksum | Status |
|------|--------------|--------|
| `GSE166321_aggrmatrix.mtx.gz` | `6abaeee543345101c520294c45ee601f` | IMMUTABLE |
| `GSE166321_aggrbarcodes.tsv.gz` | `5ac0289267db2fbf8abb07218be0f99b` | IMMUTABLE |
| `GSE166321_aggrfeatures.tsv.gz` | `aee7b6f2cf83ee113b1d6f5f070915a7` | IMMUTABLE |

### Verification Summary

| Check | Type | Result | Details |
|-------|------|--------|---------|
| Dimensions | EXACT | PASS | 27,998 genes × 57,029 cells × 115,750,807 nnz preserved |
| Cell barcodes | EXACT | PASS | 57,029/57,029 barcodes match in exact order |
| Gene IDs (Ensembl) | EXACT | PASS | 27,998/27,998 gene IDs match exactly |
| Gene symbols | EXACT | PASS | 27,933 exact + 65 duplicates handled with suffix |
| Count values | SPOT CHECK | PASS | 500/500 sampled values match original MTX |
| Barcode-to-sample mapping | EXACT | PASS | All 16 samples correctly assigned |
| No transformations | HEURISTIC | PASS | Values are integers, no normalization detected |

### Detailed Verification Results

**What was EXACTLY verified (100% coverage):**
- Matrix dimensions (genes, cells, non-zero entries)
- All 57,029 cell barcodes in exact order
- All 27,998 Ensembl gene IDs
- Barcode suffix → sample name mapping for all cells
- Treatment assignments for all 16 samples
- Presence of all 16 barcode suffixes (1-16)

**What was SPOT CHECKED (sampled):**
- 500 count values sampled at regular intervals from MTX file
- All 500 matched corresponding AnnData entries exactly

**Heuristic checks:**
- Values are integers (confirms raw counts, not normalized)
- No negative values (no scaling applied)
- No very small non-zero values (no log-transform)
- Value range: [1, 183] (consistent with UMI counts)

### Data Transformations Applied

| Transformation | Applied? | Notes |
|----------------|----------|-------|
| Filtering (cells) | NO | 57,029 cells preserved |
| Filtering (genes) | NO | 27,998 genes preserved |
| Normalization | NO | Raw integer counts |
| Log transform | NO | Values are integers |
| Scaling | NO | No negative values |
| Imputation | NO | Sparse zeros preserved |
| Aggregation | NO | Individual cells preserved |
| Count modification | NO | 500/500 spot check matched |

### Gene Symbol Duplicate Handling

65 gene symbols appeared multiple times in the original features file. These were made unique by appending `-1`, `-2`, etc. suffixes. The original Ensembl gene IDs are preserved in `adata.var['gene_id']` for unambiguous reference.

### Barcode-to-Mouse Mapping Verification

The mapping was verified against the authors' code in `2_create_monocle3CDS.r`:

| Suffix | Sample | Treatment | Verified |
|--------|--------|-----------|----------|
| -1 | AE3DGELIB | E | ✓ |
| -2 | AEC13DGELIB | EC | ✓ |
| -3 | AEC23DGELIB | EC | ✓ |
| -4 | AEP13DGELIB | EP | ✓ |
| -5 | AEP23DGELIB | EP | ✓ |
| -6 | AEPC13DGELIB | EPC | ✓ |
| -7 | AEPC23DGELIB | EPC | ✓ |
| -8 | AV3DGELIB | V | ✓ |
| -9 | BE3DGELIB | E | ✓ |
| -10 | BEC13DGELIB | EC | ✓ |
| -11 | BEC23DGELIB | EC | ✓ |
| -12 | BEP13DGELIB | EP | ✓ |
| -13 | BEP23DGELIB | EP | ✓ |
| -14 | BEPC13DGELIB | EPC | ✓ |
| -15 | BEPC23DGELIB | EPC | ✓ |
| -16 | BV3DGELIB | V | ✓ |

---

## 11. References

- Sidiropoulos DN, et al. (2022) Cancer Immunology Research 10(5):656-669. [DOI](https://doi.org/10.1158/2326-6066.CIR-21-0170)
- [GitHub Repository](https://github.com/Dimitri-Sid/Entinostat_ICI_scRNAseq)
- [GEO FTP](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE166nnn/GSE166321/suppl/)
- [PMC Full Text](https://pmc.ncbi.nlm.nih.gov/articles/PMC9064912/)
