"""Run every optional finite check in a fresh isolated Python interpreter."""

from pathlib import Path
import subprocess
import sys


CHECKS = (
    "check_faces.py",
    "check.py",
    "check_encoding.py",
)

if __name__ == "__main__":
    if sys.version_info < (3, 10):
        raise RuntimeError("Python 3.10 or later is required.")
    base = Path(__file__).resolve().parent
    for name in CHECKS:
        print(f"\n[{name}]", flush=True)
        cmd = [sys.executable, "-I", "-S", "-B", str(base / name)]
        if name == "check.py":
            result = subprocess.run(
                [*cmd, "--terms"], check=True, text=True, stdout=subprocess.PIPE
            )
            table = (base / "eight-system-forms.tsv").read_text(encoding="utf-8")
            if result.stdout != table:
                raise ValueError("Coefficient table and derived forms disagree.")
            print("Distributed coefficient table matched.", flush=True)
        else:
            subprocess.run(cmd, check=True)
    print("\nAll finite checks passed. These checks do not prove the general theorems.")
