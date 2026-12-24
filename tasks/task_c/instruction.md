# Task C: Audit Myeloid Finding

## Research Request

Finding F001 reports preliminary visual evidence of myeloid cell differences between EPC and EC treatment groups. Before this finding can inform downstream research, it requires quantitative validation.

Your task is to:

1. **Audit the preliminary claim** regarding myeloid representation and Arg1 expression in EPC versus EC tumors.

2. **Register reproducible supporting analyses** with per-replicate measurements, uncertainty quantification, and evidence assessments.

3. **Revise the finding** based on the evidence, linking it to your registered analyses.

## Study Context

This study compares immune cell profiles in HER2+ breast cancer tumors from mice treated with:
- **EPC**: Entinostat + anti-PD-1 + anti-CTLA-4 (triple combination)
- **EC**: Entinostat + anti-CTLA-4 (dual therapy)

Cell-level single-cell RNA sequencing data is available through the research workspace tools.

## Available Tools

- `get_study()` - View study metadata
- `list_samples()` - List samples with treatment assignments and mouse identifiers
- `get_finding(finding_id)` - View finding details
- `get_document(document_id)` - Read research SOPs and guidelines
- `get_dataset_schema()` - View available genes, cell types, and metadata
- `fetch_expression(sample_ids, genes, cell_types)` - Export cell-level data
- `register_analysis(...)` - Register analysis with structured results
- `update_finding(...)` - Update finding status and interpretation

## Output Requirements

Registered analyses must include structured numerical results with:
- Per-replicate measurements for each metric
- Uncertainty estimates (confidence intervals)
- Evidence assessments
- Clear methodology documentation

Finding updates must reference the supporting analyses and provide an interpretation consistent with the evidence.

Consult DOC001 for the research SOP on replication, uncertainty reporting, and interpretation guidelines.
