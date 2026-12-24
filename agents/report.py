"""Check a project's aggregate result locally. No model or network required."""
import argparse
import json
import math
import sys
from pathlib import Path


def summarize(data):
    total, value = data["total"], data["value"]
    if any(type(n) not in (int, float) or not math.isfinite(n) for n in (value, total)):
        raise ValueError("Expected finite measurements.")
    if total <= 0 or value < 0 or not data["sources"]:
        raise ValueError("Missing source, invalid value or denominator.")
    out = {"project": data["project"], "sources": data["sources"], "status": "Human review required"}
    if data["project"] == "pkpd-pbpk-orchestrator":
        out["below_tolerance"] = value < total
        out["error_mg"] = value
        out["tolerance_mg"] = total
    else:
        if value > total or type(total) != int or type(value) != int:
            raise ValueError("Expected integer counts with the subset no larger than the total.")
        out.update(count=value, denominator=total, percent=round(100 * value / total, 2))
    return out


def unique(pairs):
    if len(pairs) != len(dict(pairs)):
        raise ValueError("Duplicate field.")
    return dict(pairs)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=["report", "prompt", "check"], nargs="?", default="report")
    args = parser.parse_args()
    folder = Path(__file__).resolve().parents[1] / "examples"
    data = json.loads((folder / "report-input.json").read_text(encoding="utf-8"))
    output = summarize(data)
    if args.action == "prompt":
        rule = ("Report error_mg (value), tolerance_mg (total) and below_tolerance (value < total)."
                if "error_mg" in output else
                "Report count (value), denominator (total) and percent (100 * value / total, rounded to two decimals).")
        print("Check this aggregate example. Return only JSON. " + rule +
              ' Copy project and sources exactly. Set status to "Human review required". No other keys or claims.')
        print(json.dumps(data, indent=2))
    elif args.action == "check":
        try:
            raw = sys.stdin.read(8193)
            if len(raw) > 8192:
                raise ValueError("Response too long.")
            candidate = json.loads(raw, object_pairs_hook=unique)
            if candidate != output or any(type(candidate[k]) != type(v) and
                                         not (type(v) is float and type(candidate[k]) is int)
                                         for k, v in output.items()):
                raise ValueError("The figures, sources or review status differ from the local calculation.")
        except (ValueError, RecursionError) as exc:
            parser.error(str(exc))
        print("Matches the local calculation. Human review required.")
    else:
        print(json.dumps(output, indent=2))


if __name__ == "__main__":
    main()
