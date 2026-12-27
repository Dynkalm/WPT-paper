"""Stress tests with power caps and a series-resistance diode."""
from robustness import *
def capped():
    results=[]
    for tag,b,u in inputs():
        for cap in [.125,.25]:
            m=clipped(b,cap)
            t,n,err=solve(b,m,cap)
            w,k,errw=solve(b,np.full(16,.25),cap)
            a=b*np.array([m,t,w])
            P=eval_env(a)
            check=np.max(abs(P-power(np.mean(np.exp(rf(a)),axis=-1))))
            assert check<1e-8 and P[1]>=P[0]-1e-10
            rec=dict(case=tag,cap=cap,rawMRT_max_fraction=np.max((b/np.linalg.norm(b))**2),
                 clippedMRT_nW=P[0],clippedMRT_SCP_nW=P[1],uniform_SCP_nW=P[2],
                 gain_pct=100*(P[1]/P[0]-1),iters=n,final_update=err,
                 uniform_iters=k,uniform_final_update=errw,max_abs_check_nW=check)
            results.append(rec)
            print(tag,cap,P,n,err,flush=True)
    save('caps.csv',results)
def series(A,rd):
    # w=log(1+i/Is),  w+rd*Is/Vd*(exp(w)-1) = v_in/Vd-y.
    # Outer Newton equation is mean(exp(w)-1) - Ky=0.
    rho=rd*Is/Vd
    y=np.zeros((len(A),1))
    for oo in range(15):
        w=A-y
        for ii in range(12):
            e=np.exp(w)
            d=(w+rho*(e-1.)-A+y)/(1+rho*e)
            w-=d
            if np.max(abs(d))<1e-12:break
        assert np.max(abs(d))<1e-10
        e=np.exp(w)
        g=e.mean(axis=1,keepdims=True)-1-K*y
        y+=g/(K+(e/(1.+rho*e)).mean(axis=1,keepdims=True))
        if np.max(abs(g))<1e-12:break
    assert np.max(abs(g))<1e-10
    return 1.e9*(Vd*y.ravel())**2/RL
def resistance():
    results=[]
    for tag,b,u in inputs():
        A=rf(b*u,65536)
        A2=rf(b*u,131072)
        base=eval_env(b*u)
        for rd in [0.,5.,10.,20.]:
            P=series(A,rd)
            check=np.max(abs(P-series(A2,rd)))
            assert check<1.e-8
            if rd==0:assert np.max(abs(base-P))<1.e-8
            rec=dict(case=tag,series_ohm=rd,MRT_nW=P[0],pair_nW=P[1],
                pair_advantage_pct=100*(1-P[0]/P[1]),max_abs_check_nW=check)
            results.append(rec)
            print(tag,rd,P,flush=True)
    save('series.csv',results)
if __name__=='__main__':
    capped()
    resistance()