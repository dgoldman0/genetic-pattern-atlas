"""Run the sealed pilot preparation with only the chromosome tag and digest changed."""
import argparse
from hashlib import sha256
from pathlib import Path
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent
PILOT = ROOT.parent / "benchmark"
PILOT_CODE = "c3d7dabe0907cd3c6a2eafe243dbce85d17eb019f8e50bb863e128737a54ab95"
CODE = "d7a9ef57cf294af899a588259a95ec65e5ed37bf54fd14c3316fd1bb997631c1"
SOURCE = "a925c112a1085faf01332bef0707b7f0304079fbd974a82de402d248037ea48b"


def reader():
    original = (PILOT / "prepare.py").read_bytes()
    if sha256(original).hexdigest() != PILOT_CODE:
        raise ValueError("pilot reader changed")
    code = (original.replace(b"chromosome 22", b"chromosome 21")
            .replace(b"chr22", b"chr21")
            .replace(b"91aeaf0d1e805cf4223c5cbf12e22afc28db1709054c42bd668337219f8fddcc",
                     SOURCE.encode()))
    if sha256(code).hexdigest() != CODE:
        raise ValueError("unexpected chromosome 21 reader")
    return code


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs")
    parser.add_argument("out")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "prepare.py"
        path.write_bytes(reader())
        subprocess.run([sys.executable, "-B", path, args.inputs, args.out], check=True)
