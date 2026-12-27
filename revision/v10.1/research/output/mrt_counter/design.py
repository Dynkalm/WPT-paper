"""Find compact tapped-delay example with a desired magnitude profile by nonlinear least squares."""
import numpy as np
from pathlib import Path
J=np.arange(16)-7.5
goal=np.array([1,.21,.15,.45,.15,.46,.744,.45,.51,.45,.76,.15,.747,.49,.26,.50])
def test(x):
    a,c,d=np.array_split(x,3)
    w=a+1j*c
    phi=np.exp(-2j*np.pi*np.outer(J,d))
    L=w*phi
    G=L.sum(axis=1)
    A=np.column_stack((phi,1j*phi,-2j*np.pi/10*J[:,None]*L))
    y=np.abs(G)
    V=((G/y).conj()[:,None]*A).real
    return y-goal,V
def fit(K,seed,span):
    rng=np.random.default_rng(seed)
    x=np.concatenate([rng.standard_normal(K)*.2,rng.standard_normal(K)*.2,np.linspace(0,span,K)+.01*rng.standard_normal(K)])
    damp=.01
    for i in range(160):
        yy,V=test(x)
        e=np.linalg.norm(yy)
        if e<1e-10:break
        delta=np.linalg.solve(V.T@V+np.eye(3*K)*damp,-V.T@yy)
        delta[2*K:]/=10
        z=x+delta
        if np.linalg.norm(test(z)[0])<e:
            x=z;damp=max(.00000001,damp*.6)
        else:damp=min(10,damp*3.5)
    a,c,d=np.array_split(x,3)
    w=(a+1j*c)*np.exp(2j*np.pi*d*7.5)
    d=d%1
    start=np.argmax(np.diff(np.r_[np.sort(d),min(d)+1]))
    offset=np.sort(d)[(start+1)%K]
    d=(d-offset)%1
    idx=np.argsort(d)
    return np.linalg.norm(test(x)[0]),max(d)*1600,sum(abs(w)),d[idx],w[idx]
if __name__=='__main__':
    for K in [6,7,8,9,10]:
        best=1e3
        for j in range(160):
            e,s,n,d,w=fit(K,j+1209,.45+.1*(j%3))
            if e<1e-6 and s+170*n<best:
                print(K,j,e,s,n,flush=True)
                best=s+170*n
                print(d.tolist(),w.tolist(),flush=True)
                np.savez('fit%d.npz'%K,d=d,w=w)
