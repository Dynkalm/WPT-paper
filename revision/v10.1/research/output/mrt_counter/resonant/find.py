import sys
sys.path.insert(0,'../../mrt_recovery')
from recovery import *
def problem(r,x=2):
    b=r*x
    st=np.argsort(-b)[:4]
    p=pair(b)+.001
    a=[solve(b,v,tol=1e-12,grid=256) for v in [b,p,I[st[0]],I[st[0]]+I[st[2]]+.001,I[st[0]]+I[st[3]]+.001,np.ones(16)]]
    info=[diagnostics(b,q[0]) for q in a]
    vals=[z['dc_nW'] for z in info]
    print("x",x,"dBm",10*np.log10(10*(V*x)**2),'R',r.tolist(),'margin',loss(max(vals[:3]),max(vals)),flush=True)
    for (u,w),v in zip(a,info):
       print('DC nW',v['dc_nW'],'rho',v['rho'],'res',v['resid'],'peak',v['peak_V'],'it',int(w[3]),'supp',focus(u),flush=True)
       print('           ',(' '.join(f'{j}:{u[j]**2:.5f}' for j in range(16) if u[j]**2>.0001)),flush=True)
def case(r,x,extra=None):
    b=r*x;idx=np.argsort(-r)
    sm=solve(b,b,tol=2e-6,grid=64,cap=360)
    sp=solve(b,pair(b)+.001,tol=2e-6,grid=64,cap=360)
    tone=solve(b,I[idx[0]],cap=0,grid=64)[1][0]
    base=max(sm[1][0],sp[1][0],tone)
    comp=solve(b,(I[idx[0]]+I[idx[2]] if extra is None else extra)+.001,tol=2e-6,grid=64,cap=360)
    score=comp[1][0]-base
    if score>1e-7:
        q=[solve(b,v,grid=128,tol=1e-10,cap=3000)[1] for v in [b,pair(b)+.001,(I[idx[0]]+I[idx[2]] if extra is None else extra)+.001]]
        if max(qq[1] for qq in q)>1e-7:return 0
        return loss(dc(max(tone,q[0][0],q[1][0])),dc(q[2][0]))
    return 0
def test(seed):
    rng=np.random.default_rng(seed)
    best=0.
    for i in range(50000):
        x=round(rng.uniform(1.25,3.4),2)
        y0=math.sqrt(2*(np.i1(x) if hasattr(np,'i1') else sum((x/2)**(2*n+1)/(math.factorial(n)*math.factorial(n+1)) for n in range(20)))/x/np.i0(x))
        y=y0+rng.uniform(-.02,.04)
        a,b=rng.choice([1,2,3,4,5,6,7],size=2,replace=False)
        if len({a,b,2*a,2*b})!=4:continue
        z=rng.uniform(.09,.48)
        r=rng.uniform(.7*z,1.3*z,size=16)
        r[0]=1;r[a]=y+rng.uniform(.0001,.05);r[2*a]=y-rng.uniform(0,.12);r[b]=y;r[2*b]=y-rng.uniform(0,.025)
        if r[a]>=1: continue
        r=np.round(r,4)
        s=case(r,x,I[0]+I[b])
        if s>best:
            best=s
            print('found',i,a,b,s,flush=True)
            problem(r,x)
if __name__=='__main__':test(int(sys.argv[1]))
