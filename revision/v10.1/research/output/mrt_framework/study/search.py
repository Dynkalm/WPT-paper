"""Finite bank challenge. All indices zero-based. Start inputs in inputs.csv."""
from recovery import *
from concurrent.futures import ProcessPoolExecutor
pairs=list(itertools.combinations(range(16),2))
def score(b,i,j):
    # Pair gradient of log of the balanced objective, via positive Bessel series.
    def ratios(x):
        a=np.ones(16);s=a.copy()
        for k in range(1,32):
            a*=x*x/(4*k*(k+J));s+=a
        return s[0],s/s[0]*np.cumprod(np.r_[1.,x/(2*J[1:])])
    A,r=ratios(b[i]/math.sqrt(2));C,t=ratios(b[j]/math.sqrt(2))
    q=(J-i)//(j-i);idx=(J-i)%(j-i)==0
    g=np.zeros(16);g[idx]=b[idx]*r[abs(1-q[idx])]*t[abs(q[idx])]
    return math.log(A*C)+np.linalg.norm(g)-(g[i]+g[j])/math.sqrt(2)
def study(job):
    k,r=job;name=r['name'];b=vector(r,'b')
    assert 0<min(b) and np.linalg.norm(b)<8
    out=[];best=-1;winner=None
    def run(z,tag,i=-1,j=-1,rank=0):
        nonlocal best,winner
        u,s=solve(b,z,cap=8000,tol=1e-9,grid=128)
        val=dc(s[0])
        if val>best:best=val;winner=u
        out.append(dict(name=name,seed=tag,i=i,j=j,score=rank,nW=val,steps=int(s[3]),move=s[1],
                        neff=1/sum(u**4),c2=sum(sorted(u**2)[-2:]),**fields(u)))
    run(b,'MRT');run(I[b.argmax()],'tone');run(np.ones(16),'uniform')
    for i,j in pairs:
        z=unit(I[i]+I[j])
        run(z+.001,'dense',i,j,score(b,i,j))
        run(z,'sparse',i,j)
    rng=np.random.default_rng(66001+k)
    for m in range(32):
        run(abs(rng.normal(size=16))**(1 if m<16 else 5),'random',m)
    if r['group']=='constructed' or name=='seven':
        for a in itertools.combinations(range(16),3):
            run(I[list(a)].sum(0)/np.sqrt(3)+.001,'triple.'+'.'.join(map(str,a)))
    u,s=solve(b,winner,grid=256,tol=2e-12,cap=30000,mask=65535)
    g=diagnostics(b,u)
    return out,dict(name=name,bank=best,**g,**fields(u))
if __name__=='__main__':
    runs=[];best=[]
    with ProcessPoolExecutor(5) as ex:
        for a,b in ex.map(study,enumerate(read('inputs.csv'))):
            runs.extend(a);best.append(b)
            if len(best)%10==0:print(len(best),b['name'],b['dc_nW'],flush=True)
    write('outcomes.csv',runs);write('best.csv',best)
