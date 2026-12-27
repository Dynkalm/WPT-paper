"""Recompute selected manuscript and response summaries from the archived rows."""
from pathlib import Path
import csv
from statistics import median
p=Path(__file__).resolve().parent
def rows(name):
    with (p/name).open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))

s=rows("sweep.csv")
assert len(s)==9696 and len(set((r['link'],r['dbm']) for r in s))==9696
print("Table III   spacing (dB), points, misses, links, largest shortfall (%)")
for step in (50,10,5,2,1):
    subset=[a for a in s if round(float(a["dbm"])*10)%step==0]
    miss=[a for a in subset if float(a["loss_one"])>1]
    print(step/10,len(subset),len(miss),len(set(a["link"] for a in miss)),max(float(a["loss_one"]) for a in subset))
print("Section VI-A   cumulative shortfall (%)")
for c in ("loss_one","loss_two","loss_three","loss_short","loss_rich"):
    x=[float(r[c]) for r in s]
    print(c,sum(t>1 for t in x),max(x))
print("Direct transmission   median shortfalls (%) from sweep reference")
for db in [-20,-10]:
    d=[t for t in rows("direct.csv") if float(t["dbm"])==db]
    print(db,[median(100*(1-float(t[k])/float(t['original_reference_nW'])) for t in d) for k in ('MRT_direct_nW','SMF3_direct_nW')])
print("Table IV   pairs, median MRT and uniform times, median paired difference (ms)")
for method in ("SCP","PGA","SQP"):
    pair=[r for r in rows("solver/pilot_pairs.csv") if r["solver"]==method]
    for r in (pair,[a for a in pair if int(a["both_kkt_le_1e_6"])]):
        print(method,len(r),*[round(1000*median(float(a[k])for a in r),3)for k in ("MRT_seconds","uniform_seconds","MRT_minus_uniform_seconds")])
print("Table VI   direct within, direct exceeds, finite within")
f=rows("pilot.csv")
print(sum(r["raw"]=="within" for r in f),sum(r["raw"]=="exceeds" for r in f),sum(float(r["updated_max_loss_pct"])<=1 for r in f))
print("Table X   runs, pass, match, KKT")
d=[r for r in rows("pilot_runs.csv") if r["phase"]=="primary"]
for key in list(dict.fromkeys(r['start'] for r in d))+["all"]:
    x=[r for r in d if key=='all' or r['start']==key]
    print(key,len(x),sum(int(r["stationary"]) for r in x),sum(int(r["matched"]) for r in x),sum(float(r["kkt"])<=1e-6 for r in x))
print("Table II   saved intervals, maximum weighted ratio")
d=rows("high_drive/joint_witness.csv")
print(len(d),max(float(r["ratio"])for r in d))
