"""Run the finite checks in fresh interpreters. Only --numerical needs third-party packages."""
from argparse import ArgumentParser
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
STANDARD = (
    "instance/channel.py",
    "instance/verify.py",
    "checks/check_reduction.py",
    "checks/check_compiler.py",
    "checks/check_truncation.py",
    "checks/check_selector.py",
    "checks/check_hk.py",
    "checks/check_coupling.py",
    "checks/check_masks.py",
    "checks/check_forest.py",
    "checks/check_decoders.py",
    "checks/check_roundtrip.py",
)
NUMERICAL = (
    "checks/check_score.py",
    "checks/optimize_masks.py",
)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--numerical", action="store_true",
                        help="run only the additional NumPy and SciPy checks")
    args = parser.parse_args()
    programs = NUMERICAL if args.numerical else STANDARD
    flags = ["-B", "-W", "error"]
    if not args.numerical:
        flags.insert(0, "-I")
    for name in programs:
        print(name, flush=True)
        subprocess.run([sys.executable, *flags, name], cwd=ROOT, check=True)
        print(flush=True)
    print("Passed", len(programs), "programs.")


if __name__ == "__main__":
    main()
