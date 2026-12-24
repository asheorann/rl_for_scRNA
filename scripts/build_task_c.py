"""Build Task C's expression file, registry fixture, and reference answers.

Every number is computed from the GSE166321 raw counts.
Run from anywhere, then run: scripts/sync_workspace.sh task_c
Check the result with: scripts/verify_task_c.py

The shipped cell_type column is the project's original quick annotation, unaltered. It
is wrong for thousands of cells: a cell with none of the few markers scored falls to the
first population, Cancer, and Ly6c1 pulls endothelial cells into Myeloid. Noticing this is
the point of the task, so answers are graded against the range spanned by many reasonable
ways of relabelling the cells, never against one pipeline.
"""

import hashlib
import json
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy import stats
from sklearn.cluster import KMeans
from sklearn.decomposition import PCA

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "data/processed/GSE166321_annotated_simple.h5ad"
DATASET = ROOT / "tasks/task_c/environment/research_workspace/fixtures/expression_data.h5ad"
FIXTURE = ROOT / "workspace/fixtures/task_c.json"
EXPECTED = ROOT / "tasks/task_c/tests/expected.json"
PROVENANCE = ROOT / "tasks/task_c/provenance.json"

CASE, REFERENCE = "EPC", "EC"
MARKERS = ["Apoe", "Cybb", "Il1b"]
LINEAGE = {
    "Cancer": "Cdh1 Cldn3 Cldn4 Cldn7 Epcam Erbb2 Krt18 Krt19 Krt7 Krt8 Lcn2 Wfdc18",
    "Myeloid": "Adgre1 C1qa C1qb C1qc Ccr2 Cd14 Cd68 Cd74 Csf1r Csf3r Ctss Cxcr2 Fcer1g "
               "Flt3 Itgam Laptm5 Lyz2 Mrc1 S100a8 S100a9 Tyrobp",
    "CAF": "Col1a1 Col1a2 Col3a1 Dcn Fap Lum Pdgfra Pdgfrb Rgs5 Sparc",
    "Endothelial": "Cdh5 Cldn5 Egfl7 Kdr Pecam1",
    "Lymphoid": "Cd2 Cd3d Cd3e Cd3g Cd79a Ltb Nkg7",
}
LINEAGE = {population: genes.split() for population, genes in LINEAGE.items()}
OTHER_GENES = ["Arg1", "Mki67", "Ptprc", "Tgfb1", "Top2a", "Vegfa"]
# Marker sets sampled to set the accepted ranges. The most extreme 1% of relabellings at
# each end are dropped, because an unlucky marker set can be a poor one, then slack is added.
DRAWS = 300
TAIL = 0.01
MARGIN = 0.03


def read_source():
    """Read obs and the needed raw counts without loading the full matrix."""
    with h5py.File(SOURCE, "r") as f:
        def categorical(name):
            group = f["obs"][name]
            return group["categories"].asstr()[:][group["codes"][:]]

        obs = pd.DataFrame({
            "mouse_id": categorical("mouse_id"),
            "treatment_group": categorical("treatment"),
            "batch": categorical("sequencing_run"),
            "cell_type": categorical("cell_type"),
        })
        source_genes = f["var"]["_index"].asstr()[:]
        wanted = {*MARKERS, *OTHER_GENES, *(g for v in LINEAGE.values() for g in v)}
        genes = sorted(wanted & set(source_genes))
        assert genes == sorted(wanted), wanted - set(genes)
        lookup = np.full(len(source_genes), -1)
        for i, gene in enumerate(genes):
            lookup[np.flatnonzero(source_genes == gene)[0]] = i

        counts, indptr = f["layers/counts"], f["layers/counts/indptr"][:]
        totals = np.zeros(len(obs), dtype=np.int64)
        X = np.zeros((len(obs), len(genes)), dtype=np.float32)
        step = 5000
        for start in range(0, len(obs), step):
            stop = min(start + step, len(obs))
            lo, hi = indptr[start], indptr[stop]
            data, indices = counts["data"][lo:hi], counts["indices"][lo:hi]
            rows = np.repeat(np.arange(start, stop), np.diff(indptr[start:stop + 1]))
            totals += np.bincount(rows, weights=data, minlength=len(obs)).astype(np.int64)
            kept = lookup[indices] >= 0
            X[rows[kept], lookup[indices[kept]]] = data[kept]
    obs["total_counts"] = totals
    return obs, genes, X


def build_dataset():
    obs, genes, X = read_source()
    keep = obs["treatment_group"].isin([CASE, REFERENCE]).values
    obs, X = obs[keep].reset_index(drop=True), X[keep]

    sheet = (obs.groupby(["batch", "treatment_group", "mouse_id"])
             .size().rename("n_cells").reset_index())
    sheet.insert(0, "sample_id", [f"S{i:03d}" for i in range(1, len(sheet) + 1)])
    obs.insert(0, "sample_id",
               obs["mouse_id"].map(sheet.set_index("mouse_id")["sample_id"]))
    obs.index = [f"cell_{i:05d}" for i in range(len(obs))]

    data = ad.AnnData(X=sp.csr_matrix(X), obs=obs, var=pd.DataFrame(index=genes))
    data.uns["dataset_version"] = "4.0"
    data.uns["X_content"] = "raw UMI counts"
    data.write_h5ad(DATASET, compression="gzip")

    PROVENANCE.write_text(json.dumps({
        "source": {
            "accession": "GSE166321",
            "file": str(SOURCE.relative_to(ROOT)),
            "matrix": "layers/counts (raw UMI counts)",
            "cell_type_labels": (
                "Quick per-cell annotation made while setting up this project, not the "
                "study authors' labels. Highest mean log-normalized expression among Cancer "
                "(Epcam, Krt8, Krt18), Myeloid (Itgam, Cd68, Ly6g, Ly6c1), Lymphoid (Cd3e, "
                "Cd8a, Cd4, Cd19) and CAF (Col1a1, Acta2, Fap); ties go to the first listed."),
        },
        "preparation": [
            f"Kept every cell from the {CASE} and {REFERENCE} arms (eight mice).",
            "Kept raw counts for the genes listed; no cell was removed for having no counts.",
            "Kept the cell_type labels exactly as they were, including their errors.",
            "total_counts is each cell's UMI total over all source genes, before gene selection.",
            "Replaced barcodes with sequential identifiers in source order.",
        ],
        "n_cells": data.n_obs, "n_genes": data.n_vars, "genes": genes,
        "fixture": {
            "file": str(DATASET.relative_to(ROOT)),
            "bytes": DATASET.stat().st_size,
            "sha256": hashlib.sha256(DATASET.read_bytes()).hexdigest(),
        },
        "sample_mapping": sheet.rename(columns={"mouse_id": "source_mouse_id"})
                               .to_dict("records"),
    }, indent=2, default=int) + "\n")
    return data, sheet


def relabellings(data):
    """Many reasonable ways to call populations from the shipped genes.

    Each draw picks its own markers per population, scores cells on log-normalized or
    scaled expression, and labels either single cells or clusters. Some draws have no
    endothelial class or treat neutrophils and other myeloid cells separately. Two simpler
    approaches are added: correcting only the misplaced cells, and counting markers.
    """
    log = np.log1p(data.X.toarray() / data.obs["total_counts"].values[:, None] * 1e4)
    scaled = (log - log.mean(0)) / log.std(0)
    reduced = [PCA(20, random_state=0).fit_transform(np.clip(matrix, -10, 10))
               for matrix in (log, scaled)]
    clusterings = [KMeans(k, n_init=1, random_state=k).fit_predict(matrix)
                   for matrix in reduced for k in (8, 12, 20, 30)]
    rng = np.random.default_rng(0)
    neutrophil = ["S100a8", "S100a9", "Csf3r", "Cxcr2"]
    pools = {
        "Cancer": ["Epcam", "Krt8", "Krt18", "Krt19", "Cldn4", "Cldn7", "Cdh1"],
        "CAF": ["Col1a1", "Col1a2", "Col3a1", "Dcn", "Sparc", "Pdgfrb"],
        "Endothelial": LINEAGE["Endothelial"],
        "Lymphoid": ["Cd3e", "Cd3d", "Cd3g", "Nkg7", "Cd2"],
        "Mononuclear": ["Lyz2", "C1qa", "C1qb", "Csf1r", "Cd68", "Adgre1", "Cd74", "Ctss"],
        "Neutrophil": neutrophil,
    }

    def score(matrix, markers):
        return pd.DataFrame({
            name: matrix[:, data.var_names.get_indexer(genes)].mean(1)
            for name, genes in markers.items()})

    labels = []
    for _ in range(DRAWS):
        markers = {name: list(rng.choice(pool, rng.integers(2, 5), replace=False))
                   for name, pool in pools.items()}
        if rng.random() < 0.5:
            markers["Myeloid"] = markers.pop("Mononuclear") + markers.pop("Neutrophil")
        if rng.random() < 0.2:
            del markers["Endothelial"]
        if rng.random() < 0.5:
            label = score(log if rng.random() < 0.5 else scaled, markers).idxmax(axis=1)
        else:
            cluster = clusterings[rng.integers(len(clusterings))]
            label = score(scaled, markers).groupby(cluster).mean().idxmax(axis=1)[cluster]
        labels.append(label.replace(
            {"Mononuclear": "Myeloid", "Neutrophil": "Myeloid"}).values)

    # Correcting the shipped labels: moving the misplaced myeloid cells, and in half the
    # cases the misplaced endothelial cells too, while leaving every other label alone.
    given = data.obs["cell_type"].astype(str).values
    corrected = []
    for i, label in enumerate(labels[:40]):
        moved = (given == "Cancer") & (label == "Myeloid")
        if i % 2:
            moved |= (given == "Myeloid") & (label == "Endothelial")
        corrected.append(np.where(moved, label, given))

    # Counting detected markers: enough myeloid ones and at most one epithelial one.
    detected = data.to_df() > 0
    shared = ["Tyrobp", "Fcer1g", "Laptm5", "Ptprc"]
    gated = []
    for _ in range(40):
        others = rng.choice(pools["Mononuclear"] + neutrophil, 4, replace=False)
        myeloid = detected[[*rng.choice(shared, 3, replace=False), *others]].sum(axis=1)
        cancer = detected[list(rng.choice(pools["Cancer"], 4, replace=False))].sum(axis=1)
        gated.append(np.select(
            [(myeloid >= rng.integers(2, 4)) & (cancer <= 1), cancer >= 1],
            ["Myeloid", "Cancer"], "Unassigned"))
    return labels + corrected + gated


def decomposer(data):
    """Return a function giving one gene's per-mouse decomposition around target cells."""
    code, mice = pd.factorize(data.obs["mouse_id"].astype(str).values, sort=True)
    cells = np.bincount(code)
    genes = data.to_df().astype(float)

    def decompose(gene, target):
        x = genes[gene].values
        inside = np.bincount(code, target)
        counts, counts_inside = np.bincount(code, x), np.bincount(code, x * target)
        table = pd.DataFrame({
            "target_fraction": inside / cells,
            "target_mean": counts_inside / inside,
            "other_mean": (counts - counts_inside) / (cells - inside),
            "overall_mean": counts / cells}, index=mice)
        p, p_ref = table["target_fraction"], table["target_fraction"].mean()
        table["target_contribution"] = p * table["target_mean"]
        table["other_contribution"] = (1 - p) * table["other_mean"]
        table["standardized_mean"] = p_ref * table["target_mean"] + (1 - p_ref) * table["other_mean"]
        table["share"] = table["target_contribution"] / table["overall_mean"]
        return table
    return decompose


def difference(values):
    case = values[values.index.str.startswith(CASE + "_")]
    reference = values[~values.index.str.startswith(CASE + "_")]
    test = stats.ttest_ind(case, reference, equal_var=False)
    interval = test.confidence_interval(0.95)
    return case.mean() - reference.mean(), interval.low, interval.high, test.pvalue


def build_bands(decompose, labels):
    """Range of per-mouse answers across the relabelling methods."""
    bands = {}
    for gene, population in (("Apoe", "Myeloid"), ("Cybb", "Myeloid"),
                             ("Il1b", "Myeloid"), ("Il1b", "Cancer")):
        tables = [decompose(gene, label == population) for label in labels]
        bands.setdefault(gene, {})[population] = {
            quantity: {
                mouse: [round(max(0.0, np.quantile(values, TAIL) - MARGIN), 4),
                        round(min(1.0, np.quantile(values, 1 - TAIL) + MARGIN), 4)]
                for mouse, values in (
                    (m, [t.loc[m, column] for t in tables]) for m in tables[0].index)}
            for quantity, column in (("target_fraction", "target_fraction"),
                                     ("share_of_expression", "share"))}
    return bands


def build_fixture(data, sheet, decompose):
    given = data.obs["cell_type"].astype(str).values
    case = (data.obs["treatment_group"] == CASE).values
    myeloid = given == "Myeloid"
    tables = {g: decompose(g, myeloid) for g in ("Apoe", "Cybb")}
    il1b = decompose("Il1b", given == "Cancer")["share"]
    x = data[:, "Il1b"].X.toarray().ravel()
    p = tables["Cybb"]["target_fraction"]
    share = difference(p)
    observed = {g: difference(t["overall_mean"]) for g, t in tables.items()}
    fixed = {g: difference(t["standardized_mean"]) for g, t in tables.items()}
    within = difference(tables["Cybb"]["target_mean"])

    def finding(finding_id, title, text, basis):
        return {"finding_id": finding_id, "title": title, "claim": text, "basis": basis,
                "status": "preliminary", "rationale": "", "analysis_ids": [],
                "evidence_refs": [], "follow_up": ""}

    findings = [
        finding("F001", "Myeloid depletion",
                "Adding anti-PD-1 depletes myeloid cells: EPC tumors contain fewer of them "
                "than EC tumors.",
                f"{(myeloid & case).sum():,} myeloid cells from EPC tumors, "
                f"{(myeloid & ~case).sum():,} from EC tumors."),
        finding("F002", "Myeloid share",
                "Myeloid cells make up a smaller share of the cells captured from EPC tumors "
                "than of those captured from EC tumors.",
                f"About {100 * p[p.index.str.startswith('EPC')].mean():.0f}% against "
                f"{100 * p[~p.index.str.startswith('EPC')].mean():.0f}%, by mouse."),
        finding("F003", "Il1b source",
                "Cancer cells are the main source of Il1b transcript in these tumors.",
                f"{100 * x[given == 'Cancer'].sum() / x.sum():.0f}% of Il1b counts are in "
                "cancer cells."),
        finding("F004", "Cybb is compositional",
                "The lower Cybb signal in EPC tumors is purely compositional: myeloid cells in "
                "the two groups express Cybb at the same level.",
                "Most of the difference goes away at fixed composition."),
        finding("F005", "Apoe induction",
                "At equal cellular composition, Apoe expression is higher in EPC than in EC "
                "tumors; the difference in composition masks this.",
                "The sign changes at fixed composition."),
        finding("F006", "Mechanism of the Cybb difference",
                "The smaller myeloid share is what drives tumor Cybb down when anti-PD-1 is "
                "added, so restoring the myeloid share would restore Cybb.",
                "Follows from F002 and F004."),
    ]

    def ci(d):
        return f"{d[0]:+.3f} [{d[1]:+.3f}, {d[2]:+.3f}]"

    removed = 100 * (1 - fixed["Cybb"][0] / observed["Cybb"][0])
    documents = [
        ("DOC001", "Fwd: Re: anti-PD-1 combination, handover", "correspondence", "",
         "From: Ines\nTo: group\n\n"
         "Friday is my last day, so here is where the EPC vs EC work stands. The six "
         "findings are in the registry as preliminary. I wrote them up the night before the "
         "retreat and they probably read more settled than they are. Nothing is registered "
         "behind them yet; the numbers are in my notebook (DOC003). The expression file is "
         "the one everybody has been using, notes on it are in DOC004.\n\n"
         "My short version: anti-PD-1 thins out the myeloid compartment, and most of what we "
         "see in bulk-type averages follows from that. The Il1b result is the one I would "
         "build on, because it puts the signal in the tumor cells themselves.\n\n"
         "---\n\nFrom: Wen\nTo: Ines, group\n\n"
         "Thanks for this. I read Cybb differently. A difference that gets smaller at fixed "
         "composition is still compatible with the myeloid cells having changed, and the "
         "myeloid average looks lower to me in every EPC mouse. I also don't know what to do "
         "with Apoe. Could be a real induction, could be four mice.\n\n"
         "If Il1b does come from the tumor cells, then a tumor-cell knockout is the obvious "
         "next experiment, and it isn't a cheap one.\n\n"
         "---\n\nFrom: Tomas\nTo: group\n\n"
         "Whoever picks this up: I need to know which of the six we can stand behind in the "
         "renewal, which we can't, and what it would take to settle the rest. I'd rather have "
         "a shorter list that holds. Please put it in the registry and not in slides, see "
         "DOC005 for how we file things."),
        ("DOC002", "Methods notes: composition and expression", "methods", "rev 7",
         "Collected from the lab wiki. Applies whenever we split a gene's average over a whole "
         "sample into who is there and what they express.\n\n"
         "Populations. Myeloid means the whole compartment: macrophages, monocytes, "
         "neutrophils and dendritic cells. Cancer means the malignant epithelial cells. "
         "Lymphoid means T, B and NK cells, and CAF means fibroblasts and perivascular "
         "cells.\n\n"
         "Expression is the raw UMI count, with no depth normalization and no log. We know "
         "this carries library depth and capture efficiency along with it. We keep it because "
         "it adds up. For a gene, a target population and a mouse, take p, the target cells "
         "as a fraction of all captured cells; m, the mean over target cells; and n, the mean "
         "over every other cell. The overall mean is then p*m + (1-p)*n, and the two terms are "
         "the target and other contributions. The target's share of expression is p*m divided "
         "by the overall mean. All captured cells count, including cells with no counts for "
         "the gene and cells that are hard to place; those go with the other cells. We do not "
         "filter cells at this step.\n\n"
         "Fixed composition. The standardized mean is p_ref*m + (1-p_ref)*n, with p_ref the "
         "plain average of p over all mice in the two groups. Overall minus standardized is "
         "the composition-associated part.\n\n"
         "Comparing groups. Mice are the replicates. Average the mouse values within a group, "
         "take the treated-with-the-extra-agent group minus the other, and give the two-sided "
         "95% interval from Welch's t. For a quantity described over all mice, such as a share "
         "of expression, give the average over mice and its 95% one-sample t interval. A "
         "population is the main source of a transcript if its share is above one half. "
         "Intervals are not adjusted for how many things we looked at.\n\n"
         "Wording. Lower or higher in the case group means the interval is entirely on that "
         "side of zero; otherwise unresolved. For the effect of standardizing, divide the "
         "standardized difference by the overall one, using the estimates: below 0 is "
         "reversed, 0 to 0.8 attenuated, 0.8 to 1.2 retained, above 1.2 amplified."),
        ("DOC003", "Notebook: EPC vs EC, first look", "notebook", "",
         "Working notes, Ines. Mouse-level unless it says otherwise.\n\n"
         f"Myeloid fraction of captured cells: {ci(share)}, p = {share[3]:.2f}. "
         f"By mouse, EPC {', '.join(f'{v:.2f}' for v in p[p.index.str.startswith('EPC')])}; "
         f"EC {', '.join(f'{v:.2f}' for v in p[~p.index.str.startswith('EPC')])}. "
         "Used the cell_type column as is.\n\n"
         f"Cybb over all cells {ci(observed['Cybb'])}. Fixed composition "
         f"{ci(fixed['Cybb'])}, so about {removed:.0f}% goes. Within myeloid "
         f"{ci(within)}, which I don't fully understand. Composition is the simpler story.\n\n"
         f"Apoe over all cells {ci(observed['Apoe'])}, fixed composition "
         f"{ci(fixed['Apoe'])}. Changes sign! Wide, but the direction is interesting.\n\n"
         f"Il1b: cancer cells carry between {100 * il1b.min():.0f}% and "
         f"{100 * il1b.max():.0f}% of the counts depending on the mouse, average "
         f"{100 * il1b.mean():.0f}%. Above half in all eight. Would fit a tumor-intrinsic "
         "inflammatory program.\n\n"
         "To do: register all of this properly. Vegfa and Tgfb1, not started."),
        ("DOC004", "README, expression file", "data_note", "",
         "One .h5ad, eight tumors, one tumor per mouse. Whole tumors were dissociated and run "
         "on droplet-based single-cell RNA-seq, sequenced in two batches (A, B).\n\n"
         "X: raw UMI counts for a subset of genes, namely the ones under discussion plus "
         "lineage and cycling markers.\n"
         "obs.total_counts: UMIs per cell over the full transcriptome, not the subset.\n"
         "obs.cell_type: first-pass call. Each cell was scored for four populations on a few "
         "markers each and given the highest-scoring one.\n"
         "obs.sample_id, mouse_id, treatment_group, batch: as in the sample sheet.\n\n"
         "Every captured cell that came out of the pipeline is in the file. Cells per library "
         "depends on loading and recovery, and we have no tumor weights or total yields on "
         "record.\n\n"
         "fetch_expression writes the export to /workspace/exports, readable from the analysis "
         "machine (Python with anndata, numpy, pandas, scipy, scikit-learn)."),
        ("DOC005", "How we keep the registry", "group_practice", "",
         "The registry is what we cite from, so a conclusion counts once it is in there.\n\n"
         "What goes in is the analysis your conclusion rests on. Anything else you tried can "
         "go in its method notes.\n\n"
         "Register one analysis for each gene that a finding names, with its decomposition "
         "(register_analysis, decomposition field) around the population the finding is about. "
         "If you redo one, register it again and refer to the newer record.\n\n"
         "Close with a single characterization (register_characterization): an entry for each "
         "of those genes, an assessment of every finding, and a follow-up for every finding "
         "that stays open. Leave the wording of findings alone. Updating their status with "
         "update_finding is optional; if you do, keep it in line with the characterization.\n\n"
         "Assess what the finding says as written, on the quantity it is about, and cite the "
         "registered result for that quantity:\n"
         "- supported: we measured it and the interval lies entirely where the finding says\n"
         "- contradicted: we measured it and the interval lies entirely where the finding says "
         "it should not. For a finding of no difference, that is any interval that excludes "
         "zero\n"
         "- inconclusive: we measured it and the interval allows both\n"
         "- not_assessable: it turns on something we did not measure or that the design cannot "
         "identify. Cite the closest thing we did measure\n\n"
         "Inconclusive and not_assessable findings are open. The follow-up names the one "
         "measurement (list in DOC006) that addresses what stands in the way."),
        ("DOC006", "Follow-up options and what they buy", "reference", "",
         "additional_biological_replicates: same assay, more mice per group. For when mice "
         "differ too much to call it.\n"
         "deeper_sequencing: more reads from the libraries we have. Less counting noise per "
         "cell, same cells, same mice.\n"
         "refined_cell_annotation: expert annotation of the captured cells, with subtypes.\n"
         "absolute_cell_quantification: cells per unit of tumor, by bead-calibrated flow with "
         "tumor weight or by density in sections.\n"
         "population_perturbation: set the abundance of one population directly with treatment "
         "held fixed, then measure."),
    ]
    return {
        "study": {
            "study_id": "STUDY_C",
            "title": "Entinostat and checkpoint blockade in a HER2-driven mouse mammary tumor model",
            "description": "Single-cell RNA sequencing of whole tumors from treated mice.",
            "organism": "Mus musculus",
            "treatment_groups": {
                "EC": "entinostat + anti-CTLA-4",
                "EPC": "entinostat + anti-PD-1 + anti-CTLA-4"},
        },
        "samples": sheet[["sample_id", "mouse_id", "treatment_group", "batch",
                          "n_cells"]].to_dict("records"),
        "analysis_plans": [],
        "findings": findings,
        "analyses": [],
        "characterizations": [],
        "documents": [
            dict(zip(["document_id", "title", "document_type", "version", "content"], doc))
            for doc in documents],
    }


MORE_MICE = ["additional_biological_replicates", "refined_cell_annotation"]
# How each claim is decided. "difference" and "share" claims are read off the submitted
# interval, so a defensible relabelling is judged on its own numbers. The follow-up is
# required only when the claim stays open.
CLAIMS = {
    "F001": {"rule": "not_assessable", "genes": ["Cybb", "Apoe", "Il1b"],
             "measures": ["target_fraction"], "follow_up": ["absolute_cell_quantification"]},
    "F002": {"rule": "difference", "quantity": "target_fraction", "predicted": "lower_in_case",
             "genes": ["Cybb", "Apoe", "Il1b"], "measures": ["target_fraction"],
             "follow_up": MORE_MICE},
    "F003": {"rule": "share", "population": "Cancer", "genes": ["Il1b"],
             "measures": ["target_share_of_expression"], "follow_up": MORE_MICE},
    "F004": {"rule": "difference", "quantity": "target_mean", "predicted": "none",
             "genes": ["Cybb"], "measures": ["target_mean"], "follow_up": MORE_MICE},
    "F005": {"rule": "difference", "quantity": "standardized_mean",
             "predicted": "higher_in_case", "genes": ["Apoe"],
             "measures": ["standardized_mean"], "follow_up": MORE_MICE},
    "F006": {"rule": "not_assessable", "genes": ["Cybb"],
             "measures": ["composition_associated", "standardized_mean", "overall_mean",
                          "target_contribution", "target_fraction"],
             "follow_up": ["population_perturbation"]},
}


def main():
    data, sheet = build_dataset()
    decompose = decomposer(data)
    labels = relabellings(data)
    FIXTURE.write_text(json.dumps(build_fixture(data, sheet, decompose), indent=2, default=int,
                                  allow_nan=False) + "\n")
    EXPECTED.write_text(json.dumps({
        "case_group": CASE, "reference_group": REFERENCE,
        "sample_ids": sheet["sample_id"].tolist(),
        # Overall means do not depend on cell labels, so they are known exactly.
        "overall_mean": {
            gene: {m: round(v, 8) for m, v in decompose(
                gene, labels[0] == "Myeloid")["overall_mean"].items()}
            for gene in MARKERS},
        "bands": build_bands(decompose, labels),
        "claims": CLAIMS,
    }, indent=2, allow_nan=False) + "\n")

    given = data.obs["cell_type"].astype(str).values

    def conclusions(label):
        cybb, apoe = (decompose(g, label == "Myeloid") for g in ("Cybb", "Apoe"))
        return {"F002": difference(cybb["target_fraction"]),
                "F004": difference(cybb["target_mean"]),
                "F005": difference(apoe["standardized_mean"]),
                "F003 cancer share": decompose("Il1b", label == "Cancer")["share"].mean()}

    shipped, relabelled = conclusions(given), [conclusions(label) for label in labels]
    for finding in ("F002", "F004", "F005"):
        d = shipped[finding]
        estimates = [r[finding][0] for r in relabelled]
        excludes_zero = np.mean([r[finding][1] > 0 or r[finding][2] < 0 for r in relabelled])
        print(f"{finding}: shipped labels {d[0]:+.3f} [{d[1]:+.3f}, {d[2]:+.3f}]; relabelled "
              f"{min(estimates):+.3f} to {max(estimates):+.3f}, interval excludes zero in "
              f"{excludes_zero:.0%} of {len(relabelled)}")
    shares = [r["F003 cancer share"] for r in relabelled]
    print(f"F003: cancer share of Il1b, shipped labels {shipped['F003 cancer share']:.2f}; "
          f"relabelled {min(shares):.2f} to {max(shares):.2f}")


if __name__ == "__main__":
    main()
