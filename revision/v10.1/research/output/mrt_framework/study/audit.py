"""Independently replay policy winners with finer grid and validate against continuous RF numerics."""
from recovery import *
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
def audit(job):
    r,rows,p=job
    b=vector(r,'b');name=r['name'];ref=float(p['ref']);d=[a for a in rows if a['seed']=='dense']
    assert len(d)==120
    for a in d:a['gain']=b[int(a['i'])]*b[int(a['j'])]
    top=sorted(d,key=lambda a:-a['gain'])
    # Re-evaluate the best retained ray from the six highest-product pairs plus MRT and tone.
    a=max(rows[:2]+top[:6],key=lambda a:float(a['nW']))
    i,j=int(a['i']),int(a['j'])
    z={'MRT':b,'tone':I[b.argmax()],'dense':unit(I[i]+I[j])+.001}[a['seed']]
    u,s=solve(b,z,cap=120000,tol=1e-11,grid=256)
    g=diagnostics(b,u);h=diagnostics(b,u,True)
    return dict(name=name,seed=a['seed'],i=i,j=j,steps=int(s[3]),direct_nW=h['dc_nW'],direct_resid=h['resid'],
        direct_gap_pct=loss(h['dc_nW'],ref),**g,**fields(u))
if __name__=='__main__':
    a=defaultdict(list)
    for r in read('outcomes.csv'):a[r['name']].append(r)
    with ProcessPoolExecutor(3) as ex:
        rows=list(ex.map(audit,[(r,a[r['name']],p)for r,p in zip(read('inputs.csv'),read('policies.csv'),strict=True)]))
    write('audit.csv',rows)
    for col in ['steps','direct_resid','direct_gap_pct','rho']:
        print(col,max(abs(r[col]) for r in rows))
    print('max DC difference',max(abs(r['direct_nW']-r['dc_nW']) for r in rows))
