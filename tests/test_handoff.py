import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def test_handoff_preserves_source_and_human_decision():
    def check(payload):
        return subprocess.run([sys.executable, "-m", "agents.handoff", "check"],
                              cwd=ROOT, input=payload, text=True, capture_output=True).returncode
    original = (ROOT / "examples/expected-handoff.json").read_text(encoding="utf-8")
    assert check(original) == 0
    assert check(original.replace("SYN-02", "SYN-01")) != 0
    assert check(original.replace("Human review required", "Approved")) != 0
    assert check(json.dumps(dict(json.loads(original), findings=[]))) != 0
    assert check('{"status":"Approved",' + original[1:]) != 0
