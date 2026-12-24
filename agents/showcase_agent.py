"""Review the metadata completeness of this project's bundled synthetic example."""

import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]


def review(case, manifest):
    if not isinstance(case, dict) or set(case) != {
        "schema_version", "synthetic", "project", "question", "required_fields", "records"
    }:
        raise ValueError("Invalid example envelope.")
    if type(case["schema_version"]) is not int or case["schema_version"] != 1 or case["synthetic"] is not True:
        raise ValueError("Only the bundled synthetic example is supported.")
    if (
        not isinstance(manifest, dict) or case["project"] != manifest.get("project")
        or not isinstance(manifest.get("name"), str) or not manifest["name"].strip()
        or manifest.get("requires_human_review") is not True
    ):
        raise ValueError("Example and agent project do not match.")
    if not isinstance(case["question"], str) or not case["question"].strip():
        raise ValueError("A question is required.")
    fields = case["required_fields"]
    if (
        not isinstance(fields, list) or not 1 <= len(fields) <= 8
        or not all(isinstance(field, str) and field.isidentifier() for field in fields)
        or len(set(fields)) != len(fields)
    ):
        raise ValueError("Invalid required metadata fields.")
    records = case["records"]
    if not isinstance(records, list) or not 1 <= len(records) <= 20:
        raise ValueError("Provide one to twenty synthetic records.")
    findings, seen = [], set()
    for record in records:
        if not isinstance(record, dict) or set(record) != {"id", "metadata"}:
            raise ValueError("Invalid record.")
        record_id, metadata = record["id"], record["metadata"]
        if (
            not isinstance(record_id, str) or not record_id.startswith("SYN-")
            or not record_id.isascii() or not record_id[4:].replace("-", "").isalnum()
            or record_id in seen
        ):
            raise ValueError("Record IDs must be unique synthetic identifiers.")
        seen.add(record_id)
        if not isinstance(metadata, dict) or set(metadata) - set(fields):
            raise ValueError("Unexpected metadata fields.")
        if any(value is not None and not isinstance(value, str) for value in metadata.values()):
            raise ValueError("Metadata values must be text or missing.")
        missing = [field for field in fields if not metadata.get(field) or not metadata[field].strip()]
        if missing:
            findings.append({"record_id": record_id, "missing_fields": missing})
    return {
        "schema_version": 1,
        "project": case["project"],
        "agent": manifest["name"],
        "question": case["question"],
        "dataset": "Bundled synthetic example",
        "records_reviewed": len(records),
        "records_with_missing_metadata": len(findings),
        "findings": findings,
        "status": "Human review required",
        "disclaimer": "Metadata completeness only; not scientific, clinical, or regulatory evidence.",
    }


def main():
    manifest = json.loads((ROOT / "agents" / "showcase_agent.json").read_text(encoding="utf-8"))
    case = json.loads((ROOT / "examples" / "evidence_case.json").read_text(encoding="utf-8"))
    print(json.dumps(review(case, manifest), indent=2, ensure_ascii=True))


if __name__ == "__main__":
    main()
