"""Prepare a minimal review prompt or check a proposed JSON handoff offline."""
import argparse
import json
import sys

from .showcase_agent import ROOT, review


def expected():
    case = json.loads((ROOT / "examples/evidence_case.json").read_text(encoding="utf-8"))
    manifest = json.loads((ROOT / "agents/showcase_agent.json").read_text(encoding="utf-8"))
    result = review(case, manifest)
    return {key: result[key] for key in ("project", "findings", "status")}


def validate(candidate):
    if candidate != expected():
        raise ValueError("Rejected: compare the project, record IDs, missing fields and status with the local result.")
    return "Matches the synthetic record check. Human review is still required."


def unique(pairs):
    if len(dict(pairs)) != len(pairs):
        raise ValueError("Duplicate JSON keys.")
    return dict(pairs)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=["prompt", "check"])
    args = parser.parse_args()
    if args.action == "prompt":
        print((ROOT / "examples/model-prompt.txt").read_text(encoding="utf-8"))
        return
    try:
        raw = sys.stdin.read(8193)
        if len(raw) > 8192:
            raise ValueError("Response too long.")
        print(validate(json.loads(raw, object_pairs_hook=unique)))
    except (ValueError, RecursionError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
