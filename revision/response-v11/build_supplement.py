"""Validate the saved comparison, then build a separate journal-facing supplement."""
import csv
import hashlib
import io
import math
from pathlib import Path
import sys
from zipfile import ZipFile, ZipInfo, ZIP_DEFLATED

HERE = Path(__file__).resolve().parent
PAPER = HERE.parent / "v10.1"


def require(ok, what):
    if not ok:
        raise ValueError(what)


def rows(data):
    result = {}
    for r in csv.DictReader(io.StringIO(data.decode("utf-8-sig"))):
        key = int(r["link"]), float(r["dbm"])
        require(key not in result, key)
        result[key] = r
    return result


def validate(files):
    sweep, pair = (rows(files[n]) for n in ("sweep.csv", "uniform.csv"))
    require(set(sweep) == set(pair) == {(i, j/10) for i in range(96) for j in range(-200,-99)}, "grid")
    misses = set()
    for k, r in pair.items():
        base = sweep[k]
        best = float(r["best"])
        require(math.isclose(best, float(base["best_nW"]), abs_tol=1e-8, rel_tol=0), k)
        for name, field in (("MRT", "M_loss"), ("uniform", "U_loss")):
            loss = 100*(1-float(r[name])/best)
            require(abs(loss-float(r[field])) < 1e-9, k)
            require((loss > 1) == (float(base["loss_one"]) > 1), k)
            if loss > 1:
                misses.add(k)
    require(len(misses) == 39 and len({i for i, _ in misses}) == 22, "miss counts")
    require(not any(db % 5 == 0 for _, db in misses), "coarse sweep")
    print("Verified 9,696 pairs, 39 shared misses on 22 links and zero misses on the 5 dB grid.")


def build(dest):
    files = {}
    with (PAPER/"inventory.csv").open(encoding="utf-8-sig") as stream:
        for row in csv.DictReader(stream):
            name = row["file"]
            if name.startswith("supplement/") or name == "research/output/mrt_recovery/uniform.csv":
                data = (PAPER/name).read_bytes()
                require(hashlib.sha256(data).hexdigest() == row["sha256"], name)
                files[name.removeprefix("supplement/") if name.startswith("supplement/") else "uniform.csv"] = data
    require(len(files) == 52, "file count")
    validate(files)
    files["README.md"] += b"\n\n" + (HERE/"paired-sweep.md").read_bytes()
    with ZipFile(dest, "x") as z:
        for name, data in sorted(files.items()):
            z.writestr(ZipInfo(name, (2026,12,27,0,0,0)), data, compress_type=ZIP_DEFLATED)
    with ZipFile(dest) as z:
        require(z.testzip() is None and all(z.read(k)==v for k,v in files.items()), "archive")
    print(dest, hashlib.sha256(dest.read_bytes()).hexdigest())


if __name__ == "__main__":
    build(Path(sys.argv[1]) if len(sys.argv)>1 else Path("WPT_numerical_supplement_v11.zip"))
