"""Read-only v10.1 checks. Standard library, Python 3.10+. No MATLAB or network."""
from collections import Counter
from fractions import Fraction
from pathlib import Path
from statistics import median
from xml.etree import ElementTree as ET
import csv
import hashlib
import json
import math
import re
import zipfile

HERE = Path(__file__).resolve().parent
STUDY = HERE.parent / "physical-regime"
SUP = HERE / "supplement"
WORK = HERE / "research/output"


def require(condition, label):
    if not condition:
        raise ValueError(label)


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def rows(file):
    return read(SUP / (file + ".csv"))


def projection(subset, source):
    data = read(source)
    require(len(subset) == len(data), str(source))
    for i, (small, big) in enumerate(zip(subset, data, strict=True)):
        require(small.items() <= big.items(), f"{source.name} row {i+2}")


def check_inventory():
    records = read(HERE / "inventory.csv")
    for item in records:
        path = HERE / item["file"]
        require(path.is_file() and path.stat().st_size == int(item["bytes"]), str(path))
        require(hashlib.sha256(path.read_bytes()).hexdigest() == item["sha256"], str(path))
    require(len({r["file"] for r in records}) == len(records), "duplicate inventory record")
    require(sum(r["file"].startswith("supplement/") for r in records) == 51, "supplement")
    print(f"Verified {len(records)} SHA-256 hashes in inventory.csv.")


def check_inputs():
    # This particular sheet is a plain numeric matrix, without a header or shared strings.
    with zipfile.ZipFile(HERE.parents[1] / "baseline/H_fulldata_expt.xlsx") as x:
        root = ET.fromstring(x.read("xl/worksheets/sheet1.xml"))
    sheet = [[float(c.findtext("{*}v")) for c in r.findall("{*}c")]
             for r in root.findall(".//{*}sheetData/{*}row")]
    with (SUP / "magnitudes.csv").open() as f:
        mag = [list(map(float, r)) for r in csv.reader(f)]
    require(sheet == mag and len(mag) == 36 and all(len(a) == 16 for a in mag), "VNA matrix")
    require(Counter(r["dBm"] for r in rows("position_checks")) == {"-10": 36, "-15": 36}, "VNA levels")
    figs = HERE / "research/figures-project/tcom_manuscript_v4/figures"
    plot = HERE / "artwork/make_matlab_figures.m"
    require(plot.read_bytes() == (figs / "matlab" / plot.name).read_bytes(), "MATLAB source")
    inputs = set(re.findall(r"fullfile\(dataDir,\s*'([^']+)'", plot.read_text(encoding="utf-8-sig")))
    require(len(inputs) == 14 and all((figs / "data" / x).is_file() for x in inputs), "plot inputs")
    paper = HERE / "paper/source"
    images = re.findall(r"\\includegraphics(?:\[.*?\])?\{([^}]+)\}", (paper / "main.tex").read_text(encoding="utf-8-sig"))
    require(len(set(images)) == 11 and all((paper / f).is_file() for f in images), "paper images")
    print("Matched 576 magnitudes to the workbook. Located 14 plot inputs and 11 LaTeX images.")


def check_sweep():
    data = rows("sweep")
    key = lambda r: (int(r["link"]), round(float(r["dbm"]) * 10))
    keys = {key(r) for r in data}
    require(len(data) == len(keys) == 9696, "sweep identifiers")
    require(keys == {(i, d) for i in range(96) for d in range(-200, -99)}, "sweep grid")
    projection(data, WORK / "mrt_recovery/bank.csv")
    names = ("loss_one", "loss_two", "loss_three", "loss_short", "loss_rich")
    for r in data:
        running = 0
        for power, loss in zip(("MRT", "tone", "split", "eight", "restart"), names):
            running = max(running, float(r[power]))
            require(abs(float(r[loss]) - 100 * (1-running/float(r["best_nW"]))) < 1e-8,
                    f"gap at {key(r)} {loss}")
    misses = [r for r in data if float(r["loss_one"]) > 1]
    require([sum(float(r[n]) > 1 for r in data) for n in names] == [39,8,2,0,0], "cascade")
    require(len({r["link"] for r in misses}) == 22 and not any(key(r)[1] % 50 == 0 for r in misses), "grid")
    require(sum(int(r["caps"]) for r in data) == 3011 and sum(int(r["caps"]) > 0 for r in data) == 352, "caps")
    require(max(abs(float(r["loss_one"])) for r in data) < 5.642, "loss ceiling")
    fixed, smf, tests = rows("fixed39"), rows("smf5"), rows("sensitivity39")
    require({key(r) for r in fixed} == {key(r) for r in misses} and len(fixed) == 39, "selected points")
    require(sum(int(r["pair_cap"]) for r in fixed) == 1, "pair update cap")
    require(len(smf) == 9696 and {key(r) for r in smf} == keys and sum(int(r["capped"]) for r in smf) == 25, "SMF")
    require(Counter(key(r) for r in tests) == {key(r):7 for r in fixed}, "sensitivity rows")
    print("Matched all 9,696 sweep rows to bank.csv. Misses above 1% vs best found: 39, 8, 2, 0, 0.")
    print("Largest cumulative shortfalls (%)", [round(max(float(r[n]) for r in data), 8) for n in names])


def check_solver():
    saved = rows("pilot_runs")
    projection(saved, STUDY / "results/endpoints.csv")
    require(Counter(a["phase"] for a in saved) == {"primary":1824, "replay":522}, "pilot counts")
    main = [r for r in saved if r["phase"] == "primary"]
    # The pilot retained the original, nonconsecutive campaign identifiers.
    ids = {r["id"] for r in rows("solver/pilot_corrections")}
    require(len(ids) == 76 and Counter(r["id"] for r in main) == {i:24 for i in ids}, "case counts")
    require(all((float(r["feas"]) <= 1e-8 and float(r["pg"]) <= 1e-6) == bool(int(r["stationary"])) for r in main), "screen")
    failed = {(r["id"], r["run"]) for r in main if r["stationary"] == "0"}
    require(len(failed) == 6 and failed == {(r["case_id"],r["run"]) for r in rows("solver/failed_runs")}, "failed list")
    require([sum(int(r[k]) for r in main) for k in ("stationary", "matched")] == [1818, 1531], "status")
    require(sum(float(r["kkt"]) <= 1e-6 for r in main) == 1192, "KKT")
    require(Counter(r["solver"] for r in rows("solver/pilot_pairs")) == {"SCP":76,"SQP":76,"PGA":76}, "paired costs")
    times = rows("timings")
    projection(times, WORK / "mrt_recovery/benchmark.csv")
    fresh = rows("fresh384")
    require(len(times) == len(fresh) == 384 and sum(int(r["mrt_verified"]) for r in fresh) == 237, "384 set")
    times_us = [median(float(r[k+"_us"]) for r in times) for k in ("base","short","full")]
    require(all(math.isclose(a,b) for a,b in zip(times_us,[95.4,170.1,294.55])), "benchmark times")
    print("Matched 2,346 solver returns. Primary: 1,818 passed, 1,531 matched, 1,192 passed KKT.")
    print("Matched 384 separate timing cases. Median microseconds:", [round(x,2) for x in times_us])


def check_certificates():
    pilot = rows("pilot")
    require(len(pilot) == 74 and Counter(r["raw"] for r in pilot) == {"within":32,"exceeds":38,"open":4}, "direct MRT")
    require(sum(float(r["updated_max_loss_pct"]) <= 1 for r in pilot) == 65, "finite SCP")
    witness = rows("high_drive/joint_witness")
    cells = rows("high_drive/uniform_cells")
    cursor = {r["name"]:Fraction(12) for r in rows("high_drive/shapes")}
    require(len(witness) == len(cells) == 608 and len(cursor) == 68, "interval counts")
    for r, c in zip(witness, cells, strict=True):
        name = r["profile"]
        lo, hi = Fraction(r["xlo"]), Fraction(r["xhi"])
        require(name == c["name"] and lo == Fraction(c["lo"]) < hi == Fraction(c["hi"]) == cursor[name], name)
        require(float(r["ratio"]) < 1 and int(r["steps"]) <= 24, "witness")
        cursor[name] = lo
    require(all(x < 12 for x in cursor.values()), "unused shape")
    cert = json.loads((SUP / "seven/certificate.json").read_text(encoding="utf-8-sig"))
    require(cert["extra_loss_percent_floor_e8"] == 137364127 and len(rows("seven/taps")) == 7, "seven paths")
    print("74 cases: 32 direct and 65 finite within 1%. Recorded interval coverage: 608 cells on 68 shapes.")
    print("Saved maximum ratio:", max(float(r["ratio"]) for r in witness))


if __name__ == "__main__":
    check_inventory()
    check_inputs()
    check_sweep()
    check_solver()
    check_certificates()
    print("PASS. These are consistency checks on saved records. Use replay.py for fresh calculations.")
