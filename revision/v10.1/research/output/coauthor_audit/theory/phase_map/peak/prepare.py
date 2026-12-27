"""Optional extraction of nominal shape ratios from prior archives."""
from pathlib import Path
from fractions import Fraction as Q
import csv
root=Path(__file__).resolve().parent
def read(p):
    with (root/p).open() as f:return list(csv.DictReader(f))
rows=[]
def add(tag,name,val):
    assert min(val)>0
    rows.append(dict(name=name,group=tag,**{'r2_'+str(j):str(v/max(val)) for j,v in enumerate(val)}))
def extract(arr,p):return [Q(arr[p+str(k+1)])**2 for k in range(16)]
for r in read('../../mrt_recovery/shapes.csv'):
    if r['shape'] in 'W13 W36 A12 W23 near flat dominant A01 A08 A17 W07 W19 W29 W33'.split():
        add('archived',r['shape'],extract(r,'raw'))
for r in read('../../mrt_framework/study/inputs.csv'):
    if r['name'] in 'A B C D E'.split():add('constructed',r['name'],extract(r,'b'))
add('constructed','Triplet',[Q(1) if j==1 else Q(3,4) if j in (7,13) else Q(4,625) for j in range(16)])
for r in read('../../mrt_framework/study/uniqueness/cases.csv'):
    if r['level']=='0' and r['key'].startswith('fresh'):
        add('simulated',r['name'],[Q(r['q'+str(k)]) for k in range(16)])
with (root/'shapes.csv').open('w',newline='') as f:
    w=csv.DictWriter(f,list(rows[0]));w.writeheader();w.writerows(rows)
