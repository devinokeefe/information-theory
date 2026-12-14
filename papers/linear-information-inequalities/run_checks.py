"""Run the five optional finite checks in separate Python interpreters."""

from pathlib import Path
import subprocess
import sys


CHECKS = (
    "check_machine.py",
    "check_controls.py",
    "check_bounds.py",
    "check_interpreter.py",
    "check_queries.py",
)


def main():
    if sys.version_info < (3, 10):
        raise RuntimeError("Python 3.10 or later is required.")
    base = Path(__file__).resolve().parent
    for name in CHECKS:
        print(f"\n[{name}]", flush=True)
        subprocess.run(
            [sys.executable, "-I", "-S", "-B", str(base / name)],
            cwd=base,
            check=True,
        )
    print("\nAll finite checks passed. These checks do not prove the general theorems.")


if __name__ == "__main__":
    main()
