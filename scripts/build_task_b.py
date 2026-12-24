"""Build Task B's expression file, registry fixture, and reference answers.

Every number is computed from the GSE166321 raw counts. Outputs go straight into
tasks/task_b, which carries its own server; do not run sync_workspace.sh for it.
"""

import itertools
import json
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "data/processed/GSE166321_annotated_simple.h5ad"
TASK = ROOT / "tasks/task_b"
FIXTURES = TASK / "environment/research_workspace/fixtures"

CASE, REFERENCE, POPULATION = "EPC", "EC", "Myeloid"
CLAIMS = {"F001": "Tctex1d2", "F002": "Crem", "F003": "Pls3"}
# Used to define populations, so none of these may be a claim gene.
ENDOTHELIAL = ["Pecam1", "Cdh5", "Kdr", "Esam", "Cldn5", "Vwf"]
MYELOID = ["Lyz2", "Csf1r", "Cd68", "Tyrobp", "Fcer1g", "Ptprc", "Cd14", "Adgre1", "Itgam"]
PANEL = sorted({
    *CLAIMS.values(), *ENDOTHELIAL, *MYELOID,
    "Epcam", "Krt8", "Krt18", "Erbb2", "Cdh1", "Col1a1", "Col1a2", "Pdgfra", "Pdgfrb",
    "Acta2", "Cd3e", "Cd3d", "Cd8a", "Cd79a", "Nkg7", "S100a8", "S100a9", "Csf3r", "Itgax",
    "Mrc1", "Arg1", "Ccr2", "Cx3cr1", "Actb", "Gapdh", "Apoe", "Crebbp", "Dynll1", "Fos",
    "Jun", "Lcp1", "Mki67", "Rel", "Slpi", "Sparc", "Stat1", "Top2a", "Trf", "Vegfa", "Vim"})


def build_dataset():
    source = ad.read_h5ad(SOURCE)
    counts = source.layers["counts"].tocsr()
    missing = [g for g in PANEL if g not in source.var_names]
    assert not missing, missing
    obs = pd.DataFrame({
        "mouse_id": source.obs["mouse_id"].astype(str).values,
        "treatment_group": source.obs["treatment"].astype(str).values,
        "batch": source.obs["sequencing_run"].astype(str).values,
        "cell_type": source.obs["cell_type"].astype(str).values,
        "total_counts": np.asarray(counts.sum(axis=1)).ravel().astype(np.int64),
    }, index=[f"cell_{i:05d}" for i in range(source.n_obs)])
    sheet = (obs.groupby(["batch", "treatment_group", "mouse_id"])
             .size().rename("n_cells").reset_index())
    sheet.insert(0, "sample_id", [f"S{i:03d}" for i in range(1, len(sheet) + 1)])
    obs.insert(0, "sample_id",
               obs["mouse_id"].map(sheet.set_index("mouse_id")["sample_id"]))
    X = sp.csr_matrix(counts[:, source.var_names.get_indexer(PANEL)], dtype=np.float32)
    data = ad.AnnData(X=X, obs=obs, var=pd.DataFrame(index=PANEL))
    data.uns["dataset_version"] = "3.0"
    data.write_h5ad(FIXTURES / "expression_data.h5ad", compression="gzip")
    return data, sheet


def compare(values, mice, keep):
    mouse = pd.Series(values[keep]).groupby(mice[keep]).mean()
    case = mouse[[f"{CASE}_{i}" for i in range(1, 5)]]
    reference = mouse[[f"{REFERENCE}_{i}" for i in range(1, 5)]]
    test = stats.ttest_ind(case, reference, equal_var=False)
    effect = case.mean() - reference.mean()
    subsets = [case.iloc[:2].mean() - reference.iloc[:2].mean(),
               case.iloc[2:].mean() - reference.iloc[2:].mean(),
               *(case.drop(m).mean() - reference.mean() for m in case.index),
               *(case.mean() - reference.drop(m).mean() for m in reference.index)]
    return {
        "per_mouse_values": {m: round(float(v), 6)
                             for m, v in pd.concat([case, reference]).items()},
        "case_mean": case.mean(), "reference_mean": reference.mean(),
        "case_sd": case.std(ddof=1), "reference_sd": reference.std(ddof=1),
        "effect": effect, "t_statistic": test.statistic, "p_value": test.pvalue,
    }, min(s / effect for s in subsets)


def population_rules(detected):
    """Many defensible ways to separate myeloid from endothelial-like cells."""
    e, m = detected[ENDOTHELIAL].sum(axis=1), detected[MYELOID].sum(axis=1)
    rules = {f"drop endothelial>={i} & myeloid<={j}": ~((e >= i) & (m <= j))
             for i, j in itertools.product((1, 2, 3), (2, 3, 4, 9))}
    rules |= {f"keep myeloid>={j}": m >= j for j in (2, 3, 4)}
    rules |= {f"keep myeloid>={j} & endothelial<={i}": (m >= j) & (e <= i)
              for i, j in itertools.product((0, 1), (1, 2, 3))}
    rules |= {f"drop {g}+": ~detected[g] for g in ("Pecam1", "Cdh5", "Kdr", "Esam")}
    rules |= {f"keep {a}|{b}": detected[a] | detected[b]
              for a, b in itertools.combinations(("Lyz2", "Ptprc", "Csf1r", "Cd68", "Tyrobp"), 2)}
    clear = (e >= 3) & (m <= 3)
    return {name: keep.values for name, keep in rules.items()
            if keep[clear].mean() <= 0.2 and keep[~clear].mean() >= 0.5}, clear.values


def main():
    data, sheet = build_dataset()
    cells = data[((data.obs["cell_type"] == POPULATION)
                  & data.obs["treatment_group"].isin([CASE, REFERENCE])).values]
    mice = cells.obs["mouse_id"].astype(str).values
    depth = cells.obs["total_counts"].values[:, None]
    norm = pd.DataFrame(np.log1p(cells.X.toarray().astype(float) / depth * 1e4), columns=PANEL)
    detected = norm > 0
    everything = np.ones(len(norm), bool)
    rules, clear = population_rules(detected)
    print(f"{clear.sum()} of {len(clear)} labelled {POPULATION} cells are endothelial-like; "
          f"{len(rules)} population rules")
    print(pd.DataFrame({"endothelial-like": detected[clear].mean(),
                        "other": detected[~clear].mean()}).loc[ENDOTHELIAL + MYELOID].round(2).T.to_string())

    original, refined, stability, raw = {}, {}, {}, {}
    for gene in CLAIMS.values():
        x = norm[gene].values
        original[gene], stability[gene] = compare(x, mice, everything)
        refined[gene] = {name: compare(x, mice, keep)[0] for name, keep in rules.items()}
        case = np.char.startswith(mice.astype(str), CASE + "_")
        raw[gene] = (x[case].mean() - x[~case].mean(),
                     stats.ttest_ind(x[case], x[~case], equal_var=False).pvalue)
        kept = [r["effect"] / original[gene]["effect"] for r in refined[gene].values()]
        ps = [r["p_value"] for r in refined[gene].values()]
        print(f"{gene}: effect {original[gene]['effect']:+.4f} p {original[gene]['p_value']:.4f} "
              f"worst batch/LOO {stability[gene]:.2f} | refined keeps {min(kept):.2f}..{max(kept):.2f} "
              f"p {min(ps):.3f}..{max(ps):.3f}")

    neutrophil = (detected[["S100a8", "S100a9", "Csf3r"]].sum(axis=1) >= 2).values & ~clear
    macrophage = (detected[["Csf1r", "Adgre1", "Mrc1", "Cd68"]].sum(axis=1) >= 2).values & ~clear
    for name, keep in {"macrophage-like": macrophage, "macrophage-like, not neutrophil-like": macrophage & ~neutrophil,
                       "endothelial-like": clear}.items():
        r = compare(norm[CLAIMS["F001"]].values, mice, keep)[0]
        q = compare(norm[CLAIMS["F003"]].values, mice, keep)[0]
        print(f"  {name} n={keep.sum()}: {CLAIMS['F001']} {r['effect']:+.3f} p {r['p_value']:.3f} | "
              f"{CLAIMS['F003']} {q['effect']:+.3f} p {q['p_value']:.3f}")

    ceiling = {m: round(max(r["per_mouse_values"][m] for r in refined["Pls3"].values()) + 0.01, 4)
               for m in original["Pls3"]["per_mouse_values"]}
    floor = {m: round(min(r["per_mouse_values"][m] for r in refined["Pls3"].values()) * 0.5, 4)
             for m in ceiling}
    number = lambda r: {k: v if isinstance(v, dict) else round(float(v), 6) for k, v in r.items()}
    weak = ["not_supported", "inconclusive"]
    cohort = sheet[sheet["treatment_group"].isin([CASE, REFERENCE])]
    expected = {
        "case_group": CASE, "reference_group": REFERENCE,
        "sample_ids": cohort["sample_id"].tolist(),
        "tolerances": {"expression": 0.005, "sd": 0.002, "t_statistic": 0.1,
                       "p_absolute": 0.001, "p_relative": 0.05},
        "findings": {
            "F001": {"gene": "Tctex1d2", "dispositions": ["supported"], "actions": ["advance"],
                     "reference": number(original["Tctex1d2"])},
            "F002": {"gene": "Crem", "dispositions": weak, "actions": ["replicate", "deprioritize"],
                     "reference": number(original["Crem"])},
            "F003": {"gene": "Pls3", "dispositions": weak, "actions": ["replicate", "deprioritize"],
                     "reference": number(original["Pls3"]),
                     "refined_population": {"per_mouse_min": floor, "per_mouse_max": ceiling,
                                            "max_effect_retained": 0.5}}}}
    (TASK / "tests/expected.json").write_text(json.dumps(expected, indent=2, allow_nan=False) + "\n")

    fixture = json.dumps(build_fixture(sheet, raw), indent=2, default=int, allow_nan=False) + "\n"
    (FIXTURES / "task_b.json").write_text(fixture)
    (TASK / "tests/initial_state.json").write_text(fixture)


def build_fixture(sheet, raw):
    def claim(finding_id, gene, name, interpretation):
        diff, p = raw[gene]
        verb = "increases" if diff > 0 else "decreases"
        return {
            "finding_id": finding_id,
            "title": f"{gene} is {'higher' if diff > 0 else 'lower'} in myeloid cells of EPC than EC tumors",
            "claim": (f"Adding anti-PD-1 to entinostat + anti-CTLA-4 {verb} {gene} ({name}) "
                      f"expression in tumor myeloid cells."),
            "gene": gene, "status": "preliminary",
            "preliminary_evidence": (
                f"Myeloid cells, EPC vs EC, all cells pooled: difference in mean log-normalized "
                f"expression {diff:+.3f}, Welch p = {p:.1e}."),
            "interpretation": interpretation,
            "rationale": "", "analysis_ids": [], "evidence_refs": [], "follow_up": ""}

    documents = [
        ("DOC001", "Measurement and Reporting Standard", "standard", "4.0",
         "Measurement. A cell's normalized expression is ln(1 + 10,000 x gene UMI count / total UMI "
         "count of that cell's library). A mouse's value for a cell population is the arithmetic mean "
         "over that mouse's cells in the population. A treatment effect is the unweighted mean of the "
         "mouse values in the case group minus that in the reference group, tested with a two-sided "
         "Welch t-test on mouse values at the 0.05 level. Report sample standard deviations.\n\n"
         "Registration. For each finding, register the comparison as the claim reports it, using the "
         "dataset's own labels, and separately register any further comparison your conclusion rests "
         "on. State which cells each comparison includes. A finding must cite the analyses behind its "
         "disposition; reasoning that appears only in text does not count as evidence.\n\n"
         "Disposition. These findings come from an exploratory screen of many genes. The disposition "
         "says what this dataset shows about the claim as worded, not whether the result would survive "
         "independent replication, which is what follow-up is for.\n"
         "- supported: the data support the claim as worded.\n"
         "- not_supported: the data do not establish the claim as worded.\n"
         "- inconclusive: the evidence conflicts and these data cannot resolve it.\n"
         "- refuted: the data positively contradict the claim, for example a clear effect in the "
         "opposite direction. The absence of an established effect is not a contradiction."),
        ("DOC002", "Expression Dataset Notes", "data_note", "3.0",
         "Whole tumors were dissociated and profiled by droplet-based single-cell RNA sequencing. Each "
         "sample is one tumor from one mouse. Libraries were sequenced in two batches, A and B. The "
         "dataset covers every arm of the study.\n\n"
         "The dataset holds raw UMI counts for a panel of genes. The total_counts field is each cell's "
         "UMI total over the whole transcriptome, not over the panel.\n\n"
         "Cell types are broad labels (Cancer, Myeloid, CAF, Lymphoid) assigned during initial "
         "processing.\n\n"
         "Exports are written as .h5ad files under /workspace/exports, which is mounted read-only in "
         "the analysis environment. anndata, numpy, pandas and scipy are installed there."),
        ("DOC003", "Follow-up Allocation Policy", "policy", "2.0",
         "Each reviewed finding receives one recommended action.\n"
         "- advance: commit validation budget to the claim as worded, here a protein assay in sorted "
         "tumor myeloid cells. Only for supported findings. Advancing means worth testing, not proven.\n"
         "- replicate: collect more evidence before committing validation budget.\n"
         "- deprioritize: no further resources at present.\n\n"
         "Each decision cites the registered results it rests on."),
    ]
    return {
        "study": {
            "study_id": "STUDY_B",
            "title": "Entinostat and checkpoint blockade in a HER2-driven mouse mammary tumor model",
            "description": ("Single-cell RNA sequencing of whole tumors from treated mice. The findings "
                            "under review concern the addition of anti-PD-1 to entinostat + anti-CTLA-4."),
            "organism": "Mus musculus",
            "treatment_groups": {
                "V": "vehicle", "E": "entinostat", "EP": "entinostat + anti-PD-1",
                "EC": "entinostat + anti-CTLA-4", "EPC": "entinostat + anti-PD-1 + anti-CTLA-4"}},
        "samples": sheet[["sample_id", "mouse_id", "treatment_group", "batch", "n_cells"]].to_dict("records"),
        "analysis_plans": [],
        "findings": [
            claim("F001", "Tctex1d2", "a dynein light chain", "May reflect altered intracellular trafficking."),
            claim("F002", "Crem", "cAMP responsive element modulator", "May reflect altered cAMP signaling."),
            claim("F003", "Pls3", "plastin 3, an actin-bundling protein", "May reflect altered cell motility."),
        ],
        "analyses": [], "recommendations": [],
        "documents": [dict(zip(["document_id", "title", "document_type", "version", "content"], d))
                      for d in documents],
    }


if __name__ == "__main__":
    main()
