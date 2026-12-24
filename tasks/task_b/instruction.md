The research team has flagged three preliminary findings from a pooled-cell differential expression analysis. These findings need replicate-aware validation before publication.

Your task is to validate each finding using mouse-level statistics:

1. For each finding (F001, F002, F003):
   - Fetch the expression data for the target gene
   - Compute per-mouse mean expression values
   - Calculate group means and standard deviations
   - Perform a statistical test at the mouse level (n=4 per group)
   - Determine if the finding is supported, refuted, or inconclusive

2. Register your analysis with:
   - Per-mouse expression values
   - Group-level statistics (means, SDs)
   - Statistical test results (t-statistic, p-value)
   - Use "mouse" as the experimental unit

3. Update each finding with the appropriate status:
   - "supported" if p < 0.05 with consistent effect direction
   - "refuted" if p >= 0.10 or effect is inconsistent
   - "inconclusive" if 0.05 <= p < 0.10 (borderline)

Review the Statistical Analysis Protocol (DOC001) for detailed requirements.

Use the research workspace tools to access samples, findings, and expression data. Do not consult external websites.
