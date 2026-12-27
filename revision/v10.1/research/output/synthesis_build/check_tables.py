"""Recount the paper's main comparisons using the accompanying saved data.
Run with Python 3.10+ and assertions enabled. This is a consistency check.
The original solvers and continuous-time interval proofs are separate studies.
"""
from collections import Counter
import csv
from fractions import Fraction
from math import isclose, pi, sqrt
from cmath import exp
from pathlib import Path
from statistics import median

if not __debug__:
    raise RuntimeError("Use Python without -O to retain the checks.")

def table(stem):
    p = Path(__file__).resolve().parent / "data" / (stem + ".csv")
    with p.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))

def ceiling(r):
    return int(r["link"]), round(10 * float(r["dbm"]))

def misses(rows, column):
    return {ceiling(r) for r in rows if float(r[column]) > 1}

# Figure 1. The last row of the saved study is a different frequency order.
v = {float(r["x"]): r for r in table("power_reversal") if r["leaders"] == "0-5-10-15"}
assert len(v) == 71
assert float(v[2]["pair_advantage_pct"]) > 1 and float(v[2.1]["pair_advantage_pct"]) < -2
print("Reversal on B, change in dB", round(float(v[2.1]["dbm"]) - float(v[2]["dbm"]), 4))

# Figure 2. Reconstruct the RF envelope from the powers and channel, in mV.
shapes = {r['name']: r for r in table("inputs_68")}
a = shapes["A12"]
gain = [sqrt(Fraction(a["r2_"+str(i)])) for i in range(16)]
env = table("A12_envelope")
for r in table("A12"):
    start = r['start']
    if start not in ("MRT","tone","pair"):
        continue
    u = [float(r['u'+str(i+1)]) for i in range(16)]
    assert abs(sum(z*z for z in u)-1) < 1e-10
    scale = sqrt(100 * .001 * 10**(float(r["dbm"])/10))
    for sample in env:
        angle = 2*pi*float(sample['time_us'])/1.6
        value = scale * abs(sum(g * z * exp(1j*j*angle) for j,(g,z) in enumerate(zip(gain,u))))
        assert abs(value*1000 - float(sample[start])) < 1e-6
    print("A12", start, "nW", round(float(r["dc_nW"]), 5))

# Table I. Read the sufficient endpoints from Report 7.
bands = table("bands")
for name, n, edge, sub in (("simulated",48,-6,39),("archived",14,-5,13),("constructed",6,-3,6)):
    group = [r for r in bands if r["group"]==name]
    assert len(group)==n and max(float(r["dBm_joint"]) for r in group) <= edge
    assert sum(float(r["dbm_1V"])>0 for r in group)==sub
    assert all(float(r["dbm_1V"])>-3 for r in group)
    print("Table I", name, n, "profiles through 0 dBm, below 1 V throughout", sub)

# Figures 4 and 7 and Table II. A point is one link at one RF ceiling.
s = table("sweep")
starts = table("starts")
grid = {(link,j) for link in range(96) for j in range(-200,-99)}
assert len(s) == len(starts) == len(grid)
assert set(map(ceiling,s)) == set(map(ceiling,starts)) == grid
bad = misses(s,"loss_one")
assert bad == misses(starts,"U_loss") == misses(starts,"M_loss")
assert len(bad)==39 and Counter(Counter(i for i,j in bad).values())[1]==13
assert all(median(int(r[k]) for r in starts)==65 for k in ["MRT_steps","uniform_steps"])
assert sum(int(r['caps']) for r in s)==3011
for row in table("resolution"):
    step = round(float(row["step_dB"])*10)
    part = [r for r in s if (ceiling(r)[1]+200) % step == 0]
    hits = misses(part,"loss_one")
    result = (len(part),len(hits),len({link for link,j in hits}))
    worst = max(float(r["loss_one"]) for r in part)
    assert result == tuple(int(row[k]) for k in ("points","misses","affected_links"))
    assert isclose(worst,float(row["worst_percent"]))
    print("Table II",step/10,"dB",result,"worst %",round(worst,4))
cols = ["loss_one","loss_two","loss_three","loss_short","loss_rich"]
for i,(field,expected) in enumerate(zip(cols,[39,8,2,0,0])):
    assert len(misses(s,field))==expected
    for r in s:
        best = max(float(r[k]) for k in ["MRT","tone","split","eight","restart"][:i+1])
        assert abs(float(r[field]) - max(0.,100*(1-best/float(r["best_nW"])))) < 1e-8
    print("Figure 7",field,expected,"above 1%, worst %",max(float(r[field]) for r in s))

# Table III. The first 16 random vectors are ordinary. The next 16 are concentrated.
b = table("B_starts")
rand = [r for r in b if r["seed"]=="random"]
dense = [r for r in b if r["seed"]=="dense"]
for q,h in [(rand[:16],0),(rand[16:],8),(dense,84)]:
    assert sum(float(r["nW"])>53 for r in q)==h
    print("Table III",len(q),"starts,",h,"above 53 nW")

# Table IV. Input scope is held fixed. Output loss and exact convergence differ.
pilot = table("pilot")
assert len(pilot)==74
assert Counter(r["raw"] for r in pilot) == {"within":32,"exceeds":38,"open":4}
assert Counter(r["new_bound"] for r in pilot) == {"verified":21,"prior":44,"open":9}
lim = [r for r in table("convergence") if r["key"].startswith("old")]
assert len(lim)==74 and sum(int(r["unique"]) for r in lim)==38
assert {int(r["key"][3:]) for r in lim} == {int(r["id"]) for r in pilot}
fresh = table("fresh384")
assert len(fresh)==384 and sum(int(r["mrt_verified"]) for r in fresh)==237
print("Table IV, successes for raw MRT, saved output and limiting sequence",32,65,38)

# Table VII is deliberately conditioned on challenging examples.
q = table("pair_study")
for field,n in (("guard",54),("gain1",98),("anchor",99),("score6",99),("gain6",100),("dense",100)):
    assert sum(float(r[field])<=1e-5 for r in q)==n
    print("Table VII",field,n,"matches out of",len(q))

# Table VIII. Summarize all returns, keeping the pilot's original stopping rules.
p = [r for r in table("pilot_runs") if r["phase"]=="primary"]
assert len(p)==1824 and sum(int(r["stationary"]) for r in p)==1818
for start in ["MRT","uniform"]:
    sel = [r for r in p if r["start"]==start]
    assert len(sel)==228 and all(int(r["matched"]) for r in sel)
    for solver in ["SCP","PGA","SQP"]:
        g = [r for r in sel if r["solver"]==solver]
        print("Table VIII",solver,start,"calls",median(int(r["nf"]) for r in g),
              "ms",round(1000*median(float(r["seconds"]) for r in g),1))
print("All saved-data checks passed.")
