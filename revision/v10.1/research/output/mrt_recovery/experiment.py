"""Deterministic experiment. Fixed policies and a separate challenger search.
Run with OPENBLAS_NUM_THREADS=1 in this folder."""
from recovery import *
from concurrent.futures import ProcessPoolExecutor
def sample():
    rng=np.random.default_rng(20261217)
    # Independent complex tapped-delay links. Each profile repeated at 8 ceilings.
    for q in range(48):
        span=[80,240,720][q%3]
        K=[5,12][(q//3)%2]
        delays=np.r_[0,np.sort(rng.uniform(0,span,K-1))]
        co=(rng.normal(size=K)+1j*rng.normal(size=K))*np.exp(-delays/span)
        h=abs(np.exp(-2j*np.pi*.000625*np.outer(J,delays))@co)
        for lev in [-20,-17.5,-15,-12.5,-10,-5,-3,0]:
            yield ('fresh',f'H{q+1:02}',lev,level(h,lev),span,K,None)
    for row in read('open.csv'):
        b=vector(row,'h')*10*np.sqrt(float(row['PT']))/V
        yield ('open',row['shape'],10*math.log10(float(row['pmax_W'])*1000),b,0,0,row)
    for name,x in centers.items():yield ('target',name,x,level(shapes[name],x),0,0,None)
def evaluate(work):
    group,name,dbm,b,span,K,old=work
    seed=int(abs(dbm)*100000)+(int(name[1:]) if name[1:].isdigit() else 999)*100000+7711
    rng=np.random.default_rng(seed)
    start=time.perf_counter()
    U,E,W,A,R,S,cost=recovery(b)
    extra_time=S[4]+cost
    def score(v):return solve(b,v,0,grid=256)[1]
    t=score(E);z=score(W)
    extra_time+=t[4]+z[4]
    # An expensive supplementary solve, distinct from the 8-step rule.
    P,rr=solve(b,pair(b)+.001)
    cand={'raw':unit(b),'MRT':U,'tone':E,'split':W,'short':A,'restart':P}
    if old is not None:cand['saved']=unit(np.maximum(vector(old,'u'),0.))
    # Independent 2048 point evaluation of all reported candidates.
    D={k:diagnostics(b,v) for k,v in cand.items()}
    out=dict(group=group,shape=name,dbm=dbm,id=old['id'] if old else '',
             span_ns=span,paths=K,**fields(b,'b'))
    for k,d in D.items():
        if k=='saved':continue
        for key in ['dc_nW','resid','rho','peak_V']:out[k+'_'+key]=d[key]
    out['saved_dc_nW']=D['saved']['dc_nW'] if old else ''
    out['old_upper_pct']=old['old_max_loss_pct'] if old else ''
    out.update(mrt_iters=int(R[3]),short_iters=int(S[3]),restart_iters=int(rr[3]),
        mrt_us=1e6*R[4],split_us=1e6*cost,extra_us=1e6*extra_time,
        restart_us=1e6*rr[4],split_tone2=float(min(W[W>0])**2) if sum(W>0)==2 else 0.)
    # A separate bank of competitors. No assumption that it is globally complete.
    vbest=max(cand,key=lambda k:D[k]['L'])
    maxL=D[vbest]['L'];v=cand[vbest];tag=vbest
    its=0;sec=0;caps=0
    tests=[('uniform',np.ones(16))]+[(f'random{j}',abs(rng.normal(size=16))) for j in range(4)]
    tests+=[(f'p{i}-{j}',I[i]+I[j]) for i,j in itertools.combinations(J,2)]
    for k,h in tests:
        a,r=solve(b,h,cap=5000,tol=1e-9,grid=128 if np.linalg.norm(b)<12 else 256)
        sec+=r[4];its+=int(r[3])+1;caps+=int(r[3]==5000)
        if r[0]>maxL+1e-10:
            aa,rc=solve(b,a,grid=256)
            sec+=rc[4];its+=int(rc[3])+1
            chk=diagnostics(b,aa)
            if chk['L']>maxL+1e-10:maxL=chk['L'];tag=k;v=aa
    dcmax=dc(maxL)
    out.update(best_seed=tag,best_dc_nW=dcmax,bank_us=sec*1e6,bank_calls=its,bank_caps=caps)
    pool=[]
    for key,entries in [('mrt',['MRT']),('guard',['tone']),('pair',['split']),('eight',['short']),('rich',['restart'])]:
        pool+=entries
        winner=max(pool,key=lambda j:D[j]['L'])
        out[key+'_loss_pct']=loss(D[winner]['dc_nW'],dcmax)
        out[key+'_choice']=winner
        if key=='eight':pick=cand[winner]
    out.update(**fields(v,'best'),**fields(pick,'method'))
    return out
def targets():
    reports=[];near=[];mix=[]
    rng=np.random.default_rng(121701)
    for name,x in centers.items():
        h=shapes[name];b=level(h,x);w,_=two(b)
        for tag,y in [('MRT',b),('uniform',np.ones(16)),('pair',pair(b)),('dense',pair(b)+.001),('tone',I[b.argmax()]),('split',w)]:
            u,info=solve(b,y,grid=256,cap=30000,tol=1e-13)
            g=diagnostics(b,u);d=diagnostics(b,u,True)
            reports.append(dict(shape=name,dbm=x,start=tag,it=int(info[3]),focus=focus(u),**d,
                errL=abs(g['L']-d['L']),errRho=abs(g['rho']-d['rho']),**fields(u)))
        # Relative changes of 0.05 dB from -0.50 to +0.50 dB and shape perturbations at fixed ceiling.
        for n in range(61):
            l=x+(n-10)*.05 if n<21 else x
            sigma=0 if n<21 else (.02 if n<41 else .10)
            a=level(h*10**(rng.normal(size=16)*sigma/20),l)
            u,e,w,z,r,s,c=recovery(a)
            p,rs=solve(a,pair(a)+.001)
            vals=[diagnostics(a,k) for k in (u,e,w,z,p)]
            M,T,F,H,P=[k['dc_nW'] for k in vals]
            near.append(dict(shape=name,trial=n,dbm=l,sigma_dB=sigma,mrt=M,tone=T,split=F,short=H,restart=P,
                  restart_win_pct=loss(max(M,T),P),rho_mrt=vals[0]['rho'],rho_restart=vals[-1]['rho'],
                  res=max(vals[0]['resid'],vals[-1]['resid']),**fields(a,'b')))
        for a in np.linspace(0,1,101):
            v=unit((1-a)*unit(b)+a*pair(b))
            u,r=solve(b,v,cap=24000,tol=1e-12,grid=256)
            mix.append(dict(shape=name,pair_weight=a,dc_nW=dc(r[0]),it=int(r[3]),res=r[1],focus=focus(u)))
    write('endpoints.csv',reports);write('neighborhoods.csv',near);write('mixtures.csv',mix)
if __name__=='__main__':
    if 'target' in sys.argv: targets()
    else:
        completed=len(read('assessment.csv')) if 'resume' in sys.argv else 0
        with ProcessPoolExecutor(4) as pool, (HERE/'assessment.csv').open('a' if completed else 'w',newline='') as f:
            for n,r in enumerate(pool.map(evaluate,list(sample())[completed:])):
                if n==0:
                    w=csv.DictWriter(f,r.keys())
                    if not completed:w.writeheader()
                w.writerow(r);f.flush()
                if n%50==0:print('cases',n+1,flush=True)
