"""Extensive competitor bank on every stress link. Score differences are empirical."""
from experiment import *
def case(r):
    i=int(r['link']);dbm=float(r['dbm'])
    b=level(vector(links[i],'h'),dbm)
    rng=np.random.default_rng(570202+i*1000+int(dbm*10))
    # Uniform, 4 independent random starts, all 120 exact pair seeds,
    # and dense perturbations of the remaining five pairs among the 4 strongest.
    tests=[('uniform',np.ones(16))]+[(f'random{j}',abs(rng.normal(size=16))) for j in range(4)]
    tests+=pairs
    tests+=[(f'd{j}-{k}',I[j]+I[k]+.001) for j,k in list(itertools.combinations(np.argsort(-b)[:4],2))[1:]]
    cap=0;iters=0;kernel=0;best=0;tag=''
    for k,h in tests:
        u,R=solve(b,h,cap=5000,tol=1e-8,grid=128)
        iters+=R[3]+1;kernel+=R[4];cap+=int(R[3]==5000)
        if R[0]>best:best=R[0];tag=k;winner=u
    val,trace=solve(b,winner,grid=256,cap=40000,tol=1e-12)
    bank=dc(trace[0]);orig=[float(r[k]) for k in ('MRT','tone','split','eight','restart')]
    check=int(float(r['res'])>1e-7 or loss(orig[0],max(orig+[bank]))>1e-5 or trace[1]>1e-7)
    if check:
        m,rr=solve(b,b,grid=256,cap=60000,tol=1.e-12)
        p,rp=solve(b,pair(b)+.001,grid=256,cap=60000,tol=1.e-12)
        w,_=two(b);z=pair(b) if np.count_nonzero(w)==1 else w
        a,_=solve(b,z,cap=8,tol=2.e-11,grid=256)
        d=[diagnostics(b,v) for v in (m,I[b.argmax()],w,a,p,val)]
        orig=[s['dc_nW'] for s in d[:5]]
        bank=d[5]['dc_nW']
        residual=max(d[j]['resid'] for j in (0,4,5))
    else:residual=max(float(r['res']),trace[1])
    ref=max(orig+[bank])
    out=dict(link=i,dbm=dbm,best_seed=tag,bank_nW=bank,best_nW=ref,caps=cap,bank_calls=int(iters),
             bank_us=kernel*1e6,checked=check,resid=residual,
             **dict(zip(('MRT','tone','split','eight','restart'),orig)))
    for m,k in enumerate(['one','two','three','short','rich']):
        out['loss_'+k]=loss(max(orig[:m+1]),ref)
    return out
pairs=[(f'p{j}-{k}',I[j]+I[k]) for j,k in itertools.combinations(J,2)]
links=read('stress_links.csv')
if __name__=='__main__':
    old=len(read('bank.csv')) if 'resume' in sys.argv else 0
    with ProcessPoolExecutor(7) as pool,(HERE/'bank.csv').open('a' if old else 'w',newline='') as f:
        for n,r in enumerate(pool.map(case,read('stress.csv')[old:],chunksize=8)):
            if n==0:
                w=csv.DictWriter(f,r.keys())
                if not old:w.writeheader()
            w.writerow(r)
            if n%50==0:f.flush()
            if n%500==0:print(n+old,flush=True)
