"""Build Task A's registry fixture and answer key directly into tasks/task_a.

Treatments, batches, mice and cell counts are the real GSE166321 design. The
library release list is a constructed scenario: S004, S005 and S009 exist and are
sound in the public data, and are withheld here only to pose the design problem.
Task A has its own server; do not run sync_workspace.sh for it.
"""

import csv
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
TASK = ROOT / "tasks/task_a"
WITHHELD = {"S004", "S005", "S009"}

SOP = """Scope. Plans are recorded for the question as asked. A colleague's proposal is a starting point, not a decision, and may be revised.

Eligibility. An analysis may use any library that is released (see the Library Release List) and has a source-mapped animal. Libraries with nominal animal linkage are not eligible. Each source-mapped library is one tumor from one mouse.

Measurement. Each library is summarized by its mean log expression in the cell population of interest. Treatment effects are differences on this log scale. Two treatments are synergistic when their joint effect differs from the sum of their separate effects on this scale.

Estimator. A plan's estimate is a weighted sum of library summaries, and the plan records the weight given to each library it uses. Libraries in different sequencing batches can differ for technical reasons, and the estimate must not absorb those differences.

Status. Status describes what the eligible libraries can say about the question.
- ready: the question can be answered without any assumption about how batches differ. The recorded weights must not rely on one.
- conditional: the question can be answered without bias only by assuming that a batch shifts log expression equally in every treatment group. Record the weights to be used under that assumption.
- blocked: the question cannot be answered without bias from the eligible libraries, even under that assumption. Record an evidence request that would resolve this.

Small groups are a limitation to document. They do not determine status, because mouse-to-mouse variance is pooled across all groups in the analysis.

New libraries. Batches A, B and pilot are closed. Requested libraries are sequenced in new batches. A request lists every library group to be produced and the batch each will be sequenced in; groups given the same batch label are sequenced together. A request should be sufficient for the question to be answered, under the equal-shift assumption, once its libraries are combined with those already eligible."""


def main():
    with (ROOT / "data/processed/sample_metadata.csv").open() as f:
        rows = list(csv.DictReader(f))
    assert len(rows) == 20
    samples = [{
        "sample_id": f"S{int(r['internal_sample_id']):03d}",
        "mouse_id": f"M{int(r['internal_sample_id']):03d}",
        "treatment_group": r["treatment"],
        "sequencing_batch": r["sequencing_run"],
        "n_cells": int(r["n_cells"]),
        "animal_linkage": "nominal" if r["is_pilot"] == "True" else "source_mapped",
    } for r in rows]

    def plan(plan_id, question, proposal):
        return {"plan_id": plan_id, "question": question, "proposal": proposal, "status": "draft"}

    state = {
        "study": {
            "study_id": "STUDY_001",
            "organism": "Mus musculus",
            "context": "HER2+ breast tumor immunotherapy",
            "treatment_groups": {
                "V": "Vehicle", "E": "Entinostat", "EP": "Entinostat + anti-PD-1",
                "EC": "Entinostat + anti-CTLA-4",
                "EPC": "Entinostat + anti-PD-1 + anti-CTLA-4"},
            "metadata_notes": [
                "Animal identity for the pilot libraries cannot be verified from available records.",
                "Cell counts are for the input matrices, before downstream QC and annotation."],
            "document_ids": ["DOC001", "DOC002"]},
        "samples": samples,
        "analysis_plans": [
            plan("P01", "Does adding anti-PD-1 to entinostat alter myeloid expression?",
                 "Shelve. The released E library was sequenced in batch A and the released EP "
                 "libraries in batch B, so the two groups share no batch."),
            plan("P02", "Does entinostat change the myeloid expression response to anti-PD-1?",
                 "Compare EP with V. If expression differs, entinostat modifies the response."),
            plan("P03", "Does adding anti-CTLA-4 to entinostat plus anti-PD-1 alter myeloid expression?",
                 "Compare all released EPC libraries with all released EP libraries."),
            plan("P04", "In entinostat-treated tumors, do anti-PD-1 and anti-CTLA-4 act "
                 "synergistically on myeloid expression?",
                 "Compare EPC with whichever of EP and EC is higher. If EPC exceeds it, call it synergy."),
        ],
        "documents": [
            {"document_id": "DOC001", "title": "Experimental Analysis Planning SOP",
             "document_type": "SOP", "version": "2.0", "content": SOP},
            {"document_id": "DOC002", "title": "Library Release List",
             "document_type": "RELEASE_LIST", "version": "2.0",
             "content": "Availability of processed libraries for this handoff. Withheld libraries "
                        "have not been delivered to the analysis team and no delivery date is set.",
             "library_release": [
                 {"sample_id": s["sample_id"],
                  "status": "withheld" if s["sample_id"] in WITHHELD else "released"}
                 for s in samples]},
        ],
    }
    expected = {
        "plans": {
            "P01": {"status": "conditional", "contrast": {"EP": 1, "E": -1}},
            "P02": {"status": "blocked", "contrast": {"EP": 1, "E": -1, "P": -1, "V": 1}},
            "P03": {"status": "ready", "contrast": {"EPC": 1, "EP": -1}},
            "P04": {"status": "conditional", "contrast": {"EPC": 1, "EP": -1, "EC": -1, "E": 1}}},
        "allowed_experimental_units": ["mouse", "animal", "sample"],
        "weight_tolerance": 0.03}

    text = json.dumps(state, indent=2) + "\n"
    (TASK / "environment/research_workspace/fixtures/task_a.json").write_text(text)
    (TASK / "tests/initial_state.json").write_text(text)
    (TASK / "tests/expected.json").write_text(json.dumps(expected, indent=2) + "\n")


if __name__ == "__main__":
    main()
