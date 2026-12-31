"""Run U095 quality gate and the complete end-to-end regression on frozen sources."""
from pathlib import Path
import os
import subprocess
import sys


def main() -> int:
    root = Path(__file__).resolve().parent
    output = root / "reports" / "upgrade095"
    output.mkdir(parents=True, exist_ok=True)
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
    commands = (
        ([sys.executable, "-m", "eda.quality_gate095", "--baseline", "data/quality_baseline_u095.json",
          "--output", str(output / "quality_audit.json")], "quality_gate.log"),
        ([sys.executable, "-m", "unittest", "discover", "-s", "tests", "-p", "test_*.py", "-v"], "regression.log"),
    )
    result = 0
    for command, filename in commands:
        with (output / filename).open("w", encoding="utf-8") as log:
            status = subprocess.run(command, cwd=root, env=env, stdout=log, stderr=subprocess.STDOUT, check=False)
        if status.returncode:
            result = 1
    return result


if __name__ == "__main__":
    raise SystemExit(main())
