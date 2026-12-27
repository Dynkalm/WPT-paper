"""Rerun from inside output/coauthor_audit/independent or pass path to output."""
from pathlib import Path
from collections import Counter
import sys,csv
def read(path):
    with path.open(encoding="utf-8-sig")as f:return list(csv.DictReader(f))
output=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parents[2]
work=output/"coauthor_audit/independent"
print("Comparison to the original archives")
b=read(work/'challengers/bank.csv')
a=read(output/'mrt_recovery/bank.csv')
assert len(a)==len(b)==9696 and [(r['link'],r['dbm']) for r in a]==[(r['link'],r['dbm']) for r in b]
print('130 additional starts at each of',len(b),'points =',130*len(b),'runs')
print('Maximum absolute difference in best observed DC (nW)',max(abs(float(x['best_nW'])-float(y['best_nW']))for x,y in zip(a,b)))
print('Max absolute difference in challenger DC alone (nW)',max(abs(float(x['bank_nW'])-float(y['bank_nW']))for x,y in zip(a,b)))
print('Counts of capped runs, original and replay',*[sum(int(r['caps'])for r in g)for g in (a,b)])
for k in ('loss_one','loss_two','loss_three','loss_short','loss_rich'):
    cases=lambda rows:{(r['link'],r['dbm'])for r in rows if float(r[k])>1}
    print(k,len(cases(b)),'above 1 percent','worst',max(float(r[k])for r in b),'same cases',cases(a)==cases(b))
    assert cases(a)==cases(b)
for k in ('uniqueness','long','both','entry'):
    old=read(output/('mrt_framework/study/uniqueness/'+k+'.csv'))
    new=read(work/('pointwise/'+k+'.csv'))
    print(k,len(new),'exact field agreement',old==new)
    assert old==new
for k,field in [('outcomes','nW'),('sensitivity','MRT_dc_nW'),('policies','ref')]:
    old=read(output/('mrt_framework/study/'+k+'.csv'))
    new=read(work/('distributed/'+k+'.csv'))
    print(k,len(new),'max absolute difference',field,max(abs(float(i[field])-float(j[field])) for i,j in zip(old,new,strict=True)))
    if k=='outcomes':
        print('capped',sum(int(r['steps'])==8000 for r in new))
    if k=='policies':
        for method in ('guard','gain1','anchor','score6','gain6','dense'):
            print(method,len([r for r in new if float(r[method])<=1.e-5]),max(float(r[method]) for r in new))
for k in ['bounds','search','fixed','results']:
    old=read(output/('mrt_global/'+k+'.csv'))
    new=read(output/('coauthor_audit/origin/scratch/old/'+k+'.csv'))
    print(k,len(new),'differing fields',Counter(key for r,s in zip(old,new,strict=True) for key in s if r[key]!=s[key]))
q=read(output/'coauthor_audit/origin/scratch/update/status.csv')
print('outward confirmations',Counter((r['group'],r['verified'])for r in q))
