"""Run the complete release checks. Requires NumPy and SciPy already installed."""
from pathlib import Path
import subprocess
import sys


def main():
    if not __debug__ or sys.version_info < (3, 10):
        raise SystemExit("Use Python >=3.10 with optimizations disabled")
    root = Path(__file__).resolve().parent
    for args in (
        ("-I", "-S", "replay.py"),
        ("replay.py", "--primary"),
        ("-m", "unittest", "discover", "-s", "tests", "-v"),
        ("-m", "unittest", "discover", "-s", "local/j", "-v"),
        ("smoke.py",),
    ):
        print("\npython -B", *args, flush=True)
        subprocess.run([sys.executable, "-B", *args], cwd=root, check=True)
    print("\nPASS: HAHPS evidence replay, unit tests and chain example.")


if __name__ == "__main__":
    main()
