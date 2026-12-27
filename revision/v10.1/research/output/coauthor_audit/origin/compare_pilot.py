"""Compare the isolated R2025b replay to the initial archived pilot."""
from pathlib import Path
from collections import Counter
import csv,sys
root=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parents[3]/'WPT-paper/revision/physical-regime/results'
fresh=Path(sys.argv[2]) if len(sys.argv)>2 else Path(__file__).resolve().parent/'scratch/rematlab'
def read(p):
    with p.open(encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))
def comparison(name,key,metrics):
    a=read(root/(name+'.csv'))
    b=read(fresh/(name+'.csv'))
    print(name,len(a),len(b))
    assert len(a)==len(b) and all(tuple(x[k] for k in key)==tuple(y[k] for k in key)for x,y in zip(a,b))
    for k in metrics:
        if k not in a[0]:continue
        v=[abs(float(x[k])-float(y[k])) for x,y in zip(a,b)]
        print(k,'max change',max(v),'above 1e-9',sum(t>1e-9 for t in v))
    return b
for name in ['cases','historical','theory','witness','probes','rf_reference','transitions']:
    if not (fresh/(name+'.csv')).exists():continue
    x=read(root/(name+'.csv'))
    y=read(fresh/(name+'.csv'))
    changes=Counter(k for i,j in zip(x,y) for k in i if i[k]!=j[k])
    print(name,len(x),len(y),'differences by field',dict(changes))
b=comparison('endpoints',['id','phase','solver','start','run'],['L','rf_W','dc_W','peak_V','pg','kkt','stationary','matched','class','iterations','flag'])
p=[r for r in b if r['phase']=='primary']
t={r['id']:r for r in read(root/'case_summary.csv')}
print('primary',len(p),'passed',sum(int(r['stationary']) for r in p))
bad=[r for r in p if int(r['stationary']) and float(r['dc_W'])==0]
print('zero stationary',[(r['id'],r['start'],r['solver'])for r in bad])
for starts in [('MRT','uniform','random1','random2'),('strongest',)]:
    s=[r for r in p if r['start']in starts]
    print(starts,len(s),Counter((r['class'],r['matched']) for r in s))
    if len(starts)==1:print('leader behavior',Counter((t[r['id']]['local'],r['matched'])for r in s))
print('KKT-check count for MRT under 1e-6',sum(float(r['kkt'])<=1e-6 and r['start']=='MRT' for r in p))
