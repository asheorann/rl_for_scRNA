"""Check Task C's fixture against the source data and its answers against the fixture.

Shares no code with build_task_c.py: counts are compared cell by cell, the numbers quoted
in the notebook are recomputed with the Welch formula written out, and one more relabelling
is checked against the accepted ranges. Needs the original dataset.
"""

import hashlib
import json
import math
from pathlib import Path
from statistics import mean, variance

import h5py
import numpy as np
import scipy.sparse as sp
from scipy.stats import t as student_t

ROOT = Path(__file__).resolve().parents[1]
TASK = ROOT / "tasks/task_c"
FIXTURE = TASK / "environment/research_workspace/fixtures/expression_data.h5ad"
SOURCE = ROOT / "data/processed/GSE166321_annotated_simple.h5ad"


def column(f, name):
    node = f["obs"][name]
    if isinstance(node, h5py.Group):
        return node["categories"].asstr()[:][node["codes"][:]]
    return node.asstr()[:] if h5py.check_string_dtype(node.dtype) else node[:]


def csr(f, path):
    g = f[path]
    return sp.csr_matrix((g["data"][:], g["indices"][:], g["indptr"][:]),
                         shape=tuple(g.attrs["shape"]))


with h5py.File(FIXTURE, "r") as f:
    genes = list(f["var"][f["var"].attrs["_index"]].asstr()[:])
    X = csr(f, "X").toarray()
    obs = {k: column(f, k) for k in
           ("sample_id", "mouse_id", "treatment_group", "batch", "cell_type", "total_counts")}

with h5py.File(SOURCE, "r") as f:
    keep = np.isin(column(f, "treatment"), ["EPC", "EC"])
    names = {"mouse_id": "mouse_id", "treatment_group": "treatment",
             "batch": "sequencing_run", "cell_type": "cell_type"}
    for ours, theirs in names.items():
        assert (obs[ours] == column(f, theirs)[keep]).all(), ours
    source_genes = list(f["var"]["_index"].asstr()[:])
    counts = csr(f, "layers/counts")[keep]
assert (np.asarray(counts.sum(axis=1)).ravel() == obs["total_counts"]).all()
assert (counts[:, [source_genes.index(g) for g in genes]].toarray() == X).all()
print(f"fixture matches source: {X.shape[0]} cells x {X.shape[1]} genes, "
      f"{(X.sum(axis=1) == 0).sum()} cells with no panel counts retained")

provenance = json.loads((TASK / "provenance.json").read_text())
assert hashlib.sha256(FIXTURE.read_bytes()).hexdigest() == provenance["fixture"]["sha256"]
sheet = {s["mouse_id"]: s for s in
         json.loads((TASK / "tests/initial_state.json").read_text())["samples"]}
for m, s in sheet.items():
    cells = obs["mouse_id"] == m
    assert cells.sum() == s["n_cells"] and set(obs["sample_id"][cells]) == {s["sample_id"]}
print("sha256 and sample sheet match")


def welch(case, reference):
    a, b = variance(case) / len(case), variance(reference) / len(reference)
    df = (a + b) ** 2 / (a**2 / (len(case) - 1) + b**2 / (len(reference) - 1))
    d, half = mean(case) - mean(reference), student_t.ppf(0.975, df) * math.sqrt(a + b)
    return {"estimate": d, "ci_low": d - half, "ci_high": d + half}


def decompose(gene, target):
    """Per-mouse quantities, using the product form of the composition-associated part."""
    x = X[:, genes.index(gene)].astype(float)
    mice = {}
    for m in sheet:
        cells = obs["mouse_id"] == m
        p, t, o = target[cells].mean(), x[cells & target].mean(), x[cells & ~target].mean()
        assert math.isclose(p * t + (1 - p) * o, x[cells].mean(), rel_tol=1e-9)
        mice[m] = {"fraction": p, "within": t, "overall": x[cells].mean(),
                   "share": x[cells & target].sum() / x[cells].sum(), "other": o}
    p_ref = mean(v["fraction"] for v in mice.values())
    for v in mice.values():
        v["standardized"] = v["overall"] - (v["fraction"] - p_ref) * (v["within"] - v["other"])
    return mice


def compare(mice, quantity):
    arm = {g: [v[quantity] for m, v in mice.items() if sheet[m]["treatment_group"] == g]
           for g in ("EPC", "EC")}
    return welch(arm["EPC"], arm["EC"])


# The notebook quotes results for the labels as shipped.
state = json.loads((TASK / "tests/initial_state.json").read_text())
text = {d["document_id"]: d["content"] for d in state["documents"]}
shipped = {g: decompose(g, obs["cell_type"] == "Myeloid") for g in ("Cybb", "Apoe")}
for gene, quantity in (("Cybb", "fraction"), ("Cybb", "overall"), ("Cybb", "standardized"),
                       ("Cybb", "within"), ("Apoe", "overall"), ("Apoe", "standardized")):
    d = compare(shipped[gene], quantity)
    quoted = f"{d['estimate']:+.3f} [{d['ci_low']:+.3f}, {d['ci_high']:+.3f}]"
    assert quoted in text["DOC003"], (gene, quantity, quoted)
shares = [v["share"] for v in decompose("Il1b", obs["cell_type"] == "Cancer").values()]
assert f"between {min(shares):.0%} and {max(shares):.0%}" in text["DOC003"] and min(shares) > 0.5
within = {g: [v["within"] for m, v in shipped["Cybb"].items()
              if sheet[m]["treatment_group"] == g] for g in ("EPC", "EC")}
print("within-myeloid Cybb, labels as shipped:",
      {g: [round(float(v), 2) for v in values] for g, values in within.items()})
print("notebook numbers reproduced from the shipped labels")

expected = json.loads((TASK / "tests/expected.json").read_text())
for gene, means in expected["overall_mean"].items():
    for m, stored in means.items():
        actual = X[obs["mouse_id"] == m, genes.index(gene)].mean(dtype=float)
        assert math.isclose(actual, stored, abs_tol=2e-8), (gene, m)

# A rule unlike the reference methods: whichever lineage has the most raw UMIs.
umis = {"Cancer": ["Epcam", "Krt8", "Krt18", "Krt19", "Cldn4", "Cldn7"],
        "Myeloid": ["Tyrobp", "Fcer1g", "Lyz2", "Laptm5", "S100a8", "S100a9"],
        "CAF": ["Col1a1", "Col1a2", "Col3a1"], "Endothelial": ["Egfl7", "Pecam1", "Cdh5"],
        "Lymphoid": ["Cd3d", "Cd3e", "Cd3g", "Nkg7"]}
totals = np.stack([X[:, [genes.index(g) for g in v]].sum(axis=1) for v in umis.values()])
called = np.where(totals.max(axis=0) > 0, np.array(list(umis))[totals.argmax(axis=0)], "None")
for gene, populations in expected["bands"].items():
    for population, bands in populations.items():
        for label, target in (("raw UMI rule", called), ("shipped labels", obs["cell_type"])):
            mice = decompose(gene, target == population)
            inside = sum(
                bands[band][m][0] <= v[key] <= bands[band][m][1] for m, v in mice.items()
                for band, key in (("target_fraction", "fraction"),
                                  ("share_of_expression", "share")))
            print(f"{gene} around {population}, {label}: {inside}/16 values in range")
            assert (inside == 16) == (label == "raw UMI rule")
