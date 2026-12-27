import sys
sys.path.insert(0,'../../mrt_recovery')
from recovery import *
def eff(u):return round(1/sum(u**4),2)
def c2(u):return round(sum(sorted(u**2)[-2:]),4)
def inspect(x,d,j=0):
    a=np.arange(16)%d==j
    lo=.1;hi=1
    u,ri=solve(x*(.25+.75*a),a,mask=sum(2**int(q)for q in np.nonzero(a)[0]),tol=1e-13,grid=256)
    for _ in range(18):
        y=(lo+hi)/2
        info=diagnostics(x*(a+y*(~a)),u)
        if info['rho']<1:lo=y
        else:hi=y
    r0=lo;lo=.1
    for _ in range(14):
        y=(lo+hi)/2;b=x*(a+y*(~a))
        v,T=solve(b,b,grid=128,tol=3e-8,cap=500)
        if np.linalg.norm(v-u)<.02:lo=y
        else:hi=y
    if r0-lo<.0001:return
    r=(r0+lo)/2;b=x*(a+r*(~a))
    m,R=solve(b,b,grid=256,tol=1e-11)
    ua=diagnostics(b,u);um=diagnostics(b,m)
    print(x,d,j,'a',round(lo,5),round(r0,5),'loss',round(loss(um['dc_nW'],ua['dc_nW']),5),'Ne',eff(u),eff(m),'c2',c2(u),c2(m),'rho',round(ua['rho'],6),round(um['rho'],6),'sep',round(np.linalg.norm(u-m),3),flush=True)
if __name__=='__main__':
 for d in [4,5,3,2]:
  for x in [1.2,1.5,2,2.5,3,4,5,7]:inspect(x,d)
