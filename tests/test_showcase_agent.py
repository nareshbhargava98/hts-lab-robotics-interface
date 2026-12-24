import copy
import json
from pathlib import Path
import runpy

import pytest


ROOT = Path(__file__).resolve().parents[1]
review = runpy.run_path(str(ROOT / "agents" / "showcase_agent.py"))["review"]


def inputs():
    case = json.loads((ROOT / "examples" / "evidence_case.json").read_text(encoding="utf-8"))
    manifest = json.loads((ROOT / "agents" / "showcase_agent.json").read_text(encoding="utf-8"))
    return case, manifest


def test_synthetic_example_matches_saved_result():
    case, manifest = inputs()
    result = review(case, manifest)
    saved = json.loads((ROOT / "examples" / "evidence_result.json").read_text(encoding="utf-8"))
    assert result == saved
    assert result["records_reviewed"] == 2
    assert result["records_with_missing_metadata"] == 1
    assert result["findings"][0]["missing_fields"] == [case["required_fields"][-1]]
    assert result["status"] == "Human review required"


def test_rejects_non_synthetic_or_ambiguous_records():
    case, manifest = inputs()
    not_synthetic = copy.deepcopy(case)
    not_synthetic["synthetic"] = False
    with pytest.raises(ValueError):
        review(not_synthetic, manifest)
    duplicate = copy.deepcopy(case)
    duplicate["records"][1]["id"] = duplicate["records"][0]["id"]
    with pytest.raises(ValueError):
        review(duplicate, manifest)
    wrong_project = copy.deepcopy(manifest)
    wrong_project["project"] = "another-project"
    with pytest.raises(ValueError):
        review(case, wrong_project)


def test_complete_metadata_has_no_findings():
    case, manifest = inputs()
    field = case["required_fields"][-1]
    case["records"][1]["metadata"][field] = "Documented"
    result = review(case, manifest)
    assert result["records_with_missing_metadata"] == 0
    assert result["findings"] == []
