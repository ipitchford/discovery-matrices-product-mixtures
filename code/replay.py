"""Run the exact checks and compare their complete transcripts, without dependencies."""
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
PROGRAMS = ["verify_search", "verify_families", "check_classification",
            "verify_certified", "statistical_failure", "binomial_example",
            "independent_checks"]
for program in PROGRAMS:
    execution = subprocess.run([sys.executable, "-B", "-O", str(HERE / (program + ".py"))],
                               cwd=HERE, capture_output=True, text=True, check=True)
    expected = (HERE / "recorded" / (program + ".txt")).read_text(encoding="utf-8")
    if execution.stdout != expected:
        raise RuntimeError(f"Transcript mismatch in {program}:\n{execution.stdout}")
    print(f"{program}: reproduced", flush=True)
print("ALL SEVEN TRANSCRIPTS REPRODUCED")
