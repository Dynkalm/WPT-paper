"""Recompute a selection of v10.1 results in a temporary directory, never in the originals."""
import argparse
import csv
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

from verify import SUP, require

JOBS = {
    "baseline": [("check_positions.py", ["position_checks.csv"]), ("baselines.py", ["direct.csv"])],
    "hardware": [("hardware/robustness.py", ["hardware/phase.csv"]),
                 ("hardware/hardware.py", ["hardware/caps.csv","hardware/series.csv"])],
    "sensitivity": [("sweep_checks.py", ["smf5.csv","fixed39.csv","sensitivity39.csv"])],
    "interval": [("high_drive/replay.py", ["high_drive/joint_witness.csv"])],
    "seven": [],
}


def compare(saved, computed):
    if saved.read_bytes() == computed.read_bytes():
        return "byte identical"
    # Text encodings, line endings and floating point libraries can differ on other hosts.
    with saved.open(encoding="utf-8-sig",newline="") as left, computed.open(encoding="utf-8-sig",newline="") as right:
        for i,(a,b) in enumerate(zip(csv.reader(left),csv.reader(right),strict=True),1):
            for j,(x,y) in enumerate(zip(a,b,strict=True),1):
                if x == y:
                    continue
                try:
                    ok = math.isclose(float(x),float(y),rel_tol=1e-10,abs_tol=1e-10)
                except ValueError:
                    ok = False
                require(ok, f"{saved.name} row {i}, column {j}: {x} vs {y}")
    return "same cells within 1e-10 absolute or relative tolerance, byte differences"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("group", nargs="?", choices=["all", *JOBS], default="all")
    group = parser.parse_args().group
    todo = list(JOBS) if group=="all" else [group]
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
    env.pop("PYTHONOPTIMIZE",None)
    with tempfile.TemporaryDirectory(prefix="wpt-") as tmp:
        dst = Path(tmp) / "supplement"
        shutil.copytree(SUP, dst)
        def run(*args):
            print("Running", *args, flush=True)
            return subprocess.run([sys.executable,"-B","-X","utf8",*args], cwd=dst,
                                  check=True, text=True, encoding="utf-8", stdout=subprocess.PIPE,env=env).stdout
        for task in todo:
            for script, outputs in JOBS[task]:
                for name in outputs:
                    # Require each output to be created anew, even when it matches the original.
                    (dst / name).unlink()
                run(script)
                for name in outputs:
                    print(name,compare(SUP / name,dst / name),flush=True)
            if task == "seven":
                ref = json.loads((SUP / "seven/certificate.json").read_text(encoding="utf-8-sig"))
                calculated = json.loads(run("seven/verify.py","seven/link.json"))
                require(calculated.get("loss_percent_floor_e8") == 136186866, "integer challenger")
                require(all(ref[k]==v for k,v in calculated.items()),"integer trace")
                print("Matched integer challenger and trajectory fields.")
                out = run("seven/compare.py")
                floor = ref["extra_loss_percent_floor_e8"]/1e8
                require(f"DC shortfall lower bound (%) {floor}" in out, "alternative pair")
                print(out.strip())
    print("Requested replays passed.")


if __name__ == "__main__":
    main()
