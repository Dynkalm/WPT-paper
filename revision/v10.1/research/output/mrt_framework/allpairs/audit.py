"""Classify all equal pair starts on one hidden quartet example. No external packages except NumPy."""
import sys
sys.path.insert(0,'../../mrt_recovery')
from recovery import *
orig=np.array([4.2279,1.2195,1.4524,1.433,1.3395,1.4503,.6464,2.5495,2.6045,.9226,1.7473,1.3343,1.2801,.9095,1.7009,2.6654])
def run(b,name):
    rays={}
    rays['MRT']=b;rays['single']=I[0];rays['quartet']=.89*I[0]+.26*(I[7]+I[8]+I[15])
    for i,j in itertools.combinations(range(16),2):rays['p%d-%d'%(i,j)]=unit(I[i]+I[j])+.001
    rows=[];ref={}
    for k,z in rays.items():
        u,s=solve(b,z,cap=30000,grid=256,tol=2e-12)
        g=diagnostics(b,u)
        if k in ('MRT','single','quartet'):ref[k]=u
        dist=[np.linalg.norm(v-u)for v in ref.values()]
        cl=list(ref.keys())[np.argmin(dist)] if min(dist)<1.e-6 else 'other'
        if not k.startswith('p'):print(k,g['dc_nW'],g['rho'],focus(u),u)
        rows.append(dict(seed=k,endpoint=cl,iterations=int(s[3]),**g,**fields(u)))
    with open(name+'.csv','w',newline='') as f:
        w=csv.DictWriter(f,rows[0].keys());w.writeheader();w.writerows(rows)
    for cl in ('single','MRT','quartet','other'):
        a=[r for r in rows[3:] if r['endpoint']==cl]
        print(cl,len(a),' '.join(r['seed'] for r in a))
    print('res',max(r['resid'] for r in rows),'iters',sum(r['iterations']for r in rows if r['seed'].startswith('p0-') or r['seed']=='MRT'))
if __name__=='__main__':run(orig,'anchors')

