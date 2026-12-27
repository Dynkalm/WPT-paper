"""Paired uniform comparison on existing stress rows and a separate kernel benchmark."""
from experiment import *
def competitor(r):
    b=level(vector(links[int(r['link'])],'h'),float(r['dbm']))
    stats={}
    for name,x in [('MRT',b),('uniform',np.ones(16))]:
        v,t=solve(b,x,grid=256,cap=60000,tol=2e-11)
        stats[name]=dc(t[0]);stats[name+'_steps']=int(t[3]);stats[name+'_res']=float(t[1])
    best=max(stats['MRT'],stats['uniform'],float(r['best_nW']))
    return dict(link=r['link'],dbm=r['dbm'],**stats,best=best,M_loss=loss(stats['MRT'],best),
                U_loss=loss(stats['uniform'],best),MU_loss=loss(max(stats['MRT'],stats['uniform']),best),
                bank_change=loss(float(r['best_nW']),best))
def benchmark():
    cases=read('assessment.csv')[:384]
    rng=np.random.default_rng(7091)
    out=[]
    for r in cases:
        b=vector(r,'b');t=I[b.argmax()]
        def base():
            _,v=solve(b,b,grid=256)
            return 1e6*v[4],int(v[3])+1
        def extra():
            w,sec=two(b)
            z=pair(b) if np.count_nonzero(w)==1 else w
            _,s=solve(b,z,cap=8,grid=256)
            _,a=solve(b,t,cap=0,grid=256)
            _,c=solve(b,w,cap=0,grid=256)
            return 1e6*(sec+s[4]+a[4]+c[4]),int(s[3])+3
        def restart():
            _,v=solve(b,pair(b)+.001,grid=256)
            return 1e6*v[4],int(v[3])+1
        trial=np.zeros((8,3,2))
        for k in range(8):
            for i in rng.permutation(3):trial[k,i]=[base,extra,restart][i]()
        a=trial[1:,:,0]
        entry={'shape':r['shape'],'dbm':r['dbm']}
        for i,name in enumerate(('base','short','full')):
            entry[name+'_us']=np.median(np.sum(a[:,:i+1],axis=1))
            entry[name+'_calls']=int(sum(trial[1,:i+1,1]))
        out.append(entry)
    write('benchmark.csv',out)
links=read('stress_links.csv')
if __name__=='__main__':
    if 'bench' in sys.argv:benchmark()
    else:
        with ProcessPoolExecutor(5) as pool:
            rows=list(pool.map(competitor,read('bank.csv'),chunksize=10))
        write('uniform.csv',rows)
