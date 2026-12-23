import json
import re
from pathlib import Path
from datetime import datetime, timezone
from mcp.server.fastmcp import FastMCP
from copy import deepcopy
from typing import Literal
from threading import Lock
from pydantic import BaseModel

state_lock = Lock()

mcp = FastMCP(
    "Research Workspace",
    host="0.0.0.0",
    port=8000,
    stateless_http=True,
    json_response=True,
)

BASE = Path(__file__).parent
FIXTURE = BASE / "fixtures/task_a.json"

RUNTIME = BASE / "runtime"
RUNTIME.mkdir(exist_ok=True)

STATE = RUNTIME / "state.json"
AUDIT = RUNTIME / "audit.jsonl"

STATE.write_text(FIXTURE.read_text())
AUDIT.write_text("")


def read_state():
    return json.loads(STATE.read_text())


def write_state(state):
    temp = STATE.with_suffix(".tmp")
    temp.write_text(json.dumps(state, indent=2))
    temp.replace(STATE)


def log_action(tool, arguments=None):
    event = {
        "timestamp": datetime.now(timezone.utc).isoformat(),
        "tool": tool,
        "arguments": arguments or {},
    }
    with AUDIT.open("a") as f:
        f.write(json.dumps(event) + "\n")
class EvidenceRequest(BaseModel):
    record_type: str
    criteria: dict[str, str | list[str]]
    purpose: str
    
@mcp.tool()
def get_study() -> dict:
    """Retrieve the study's experimental design and context."""
    log_action("get_study")
    return read_state()["study"]


@mcp.tool()
def list_samples() -> list:
    """Retrieve the experimental sample sheet."""
    log_action("list_samples")
    return read_state()["samples"]


@mcp.tool()
def list_findings() -> list:
    """Retrieve existing preliminary research findings."""
    log_action("list_findings")
    return read_state()["findings"]


@mcp.tool()
def list_analysis_plans() -> list:
    """Retrieve existing research analysis plans."""
    log_action("list_analysis_plans")
    return read_state()["analysis_plans"]

@mcp.tool()
def save_analysis_plan(
    plan_id: str,
    status: Literal["draft", "ready", "blocked"],
    rationale: str,
    case_group: str | None = None,
    reference_group: str | None = None,
    case_sample_ids: list[str] | None = None,
    reference_sample_ids: list[str] | None = None,
    covariates: list[str] | None = None,
    method: str = "",
    evidence_refs: list[str] | None = None,
    evidence_requests: list[EvidenceRequest] | None = None,
    follow_up: str = "",
    experimental_unit: Literal[
        "cell", "sample", "mouse", "animal",
        "donor", "patient", "other"
    ] | None = None,
) -> dict:
    """Save or revise a research analysis plan, including its
    disposition, selected samples, experimental unit, supporting
    evidence and outstanding requirements.

    Include all fields that remain relevant to the revised plan.
    """

    case_sample_ids = case_sample_ids or []
    reference_sample_ids = reference_sample_ids or []

    with state_lock:
        state = read_state()

        plan = next(
            (p for p in state["analysis_plans"]
             if p["plan_id"] == plan_id),
            None,
        )

        if plan is None:
            log_action("save_analysis_plan", {
                "plan_id": plan_id,
                "outcome": "rejected",
                "reason": "Unknown plan ID",
            })
            raise ValueError(f"Unknown plan: {plan_id}")

        known = {s["sample_id"] for s in state["samples"]}

        unknown = set(
            case_sample_ids + reference_sample_ids
        ) - known

        if unknown:
            log_action("save_analysis_plan", {
                "plan_id": plan_id,
                "outcome": "rejected",
                "reason": "Unknown sample IDs",
                "unknown_ids": sorted(unknown),
            })
            raise ValueError(f"Unknown sample IDs: {sorted(unknown)}")

        before = deepcopy(plan)

        plan.update({
            "status": status,
            "case_group": case_group,
            "reference_group": reference_group,
            "case_sample_ids": case_sample_ids,
            "reference_sample_ids": reference_sample_ids,
            "covariates": covariates or [],
            "method": method,
            "evidence_refs": evidence_refs or [],
            "evidence_requests": [
                request.model_dump()
                for request in (evidence_requests or [])
            ],
            "rationale": rationale,
            "follow_up": follow_up,
            "experimental_unit": experimental_unit,
        })

        write_state(state)

        log_action("save_analysis_plan", {
            "outcome": "saved",
            "before": before,
            "after": plan,
        })

        return deepcopy(plan)
    
LITERATURE = BASE / "fixtures" / "literature.json"


def read_literature():
    return json.loads(LITERATURE.read_text())


@mcp.tool()
def search_literature(query: str, limit: int = 5) -> list:
    """Search the available scientific literature collection."""
    log_action("search_literature", {"query": query})

    terms = set(re.findall(r"\w+", query.lower()))
    results = []

    for paper in read_literature():
        searchable = (
            paper["title"] + " "
            + " ".join(paper["keywords"]) + " "
            + paper["content"]
        ).lower()

        words = set(re.findall(r"\w+", searchable))
        score = len(terms & words)

        if score > 0:
            result = {
                k: paper[k]
                for k in [
                    "paper_id", "title", "authors", "year", "doi"
                ]
            }
            results.append((score, result))

    results.sort(key=lambda x: (-x[0], x[1]["paper_id"]))

    return [
        result for _, result in results[:max(1, min(limit, 20))]
    ]


@mcp.tool()
def get_paper(paper_id: str) -> dict:
    """Retrieve a literature record and its available local text."""
    log_action("get_paper", {"paper_id": paper_id})

    for paper in read_literature():
        if paper["paper_id"] == paper_id:
            return paper

    raise ValueError(f"Unknown paper ID: {paper_id}")

@mcp.tool()
def list_documents() -> list:
    """List available internal research documents."""
    log_action("list_documents")

    return [
        {
            "document_id": d["document_id"],
            "title": d["title"],
            "document_type": d["document_type"],
            "version": d["version"],
        }
        for d in read_state().get("documents", [])
    ]


@mcp.tool()
def get_document(document_id: str) -> dict:
    """Retrieve an internal research document."""
    log_action("get_document", {
        "document_id": document_id
    })

    for document in read_state().get("documents", []):
        if document["document_id"] == document_id:
            return document

    raise ValueError(f"Unknown document: {document_id}")

if __name__ == "__main__":
    mcp.run(transport="streamable-http")