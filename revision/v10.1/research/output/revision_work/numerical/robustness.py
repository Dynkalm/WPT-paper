"""Numerical stress tests for 16-tone WPT. Python 3 + NumPy 2.3.5.
Run in this folder with inputs.csv. No network or additional files required.
"""
from pathlib import Path
import numpy as np, csv, math
HERE=Path(__file__).resolve().parent
Vd=0.027153
Is=5e-6
RL=1600.
Rs=50.
K=Vd/(RL*Is)
Q=256
J=np.arange(16)
N=2048
SEED=3198
SIGMAS=[5,10,20]
COEF=np.array([1.0/math.factorial(i)**2 for i in range(33)])
DCOEF=COEF[1:]*np.arange(1,len(COEF))
def save(filename,rows):
    with (HERE/filename).open('w',newline='') as stream:
        w=csv.DictWriter(stream,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
def read(filename):
    with open(filename,encoding='utf-8-sig') as stream:
        return list(csv.DictReader(stream))
def inputs():
    for rec in read(HERE/'inputs.csv'):
        b=np.array([float(rec[f'b{j}']) for j in J])
        u=np.array([[float(rec[f'{s}{j}']) for j in J] for s in ['MRT','pair']])
        assert np.max(abs(np.linalg.norm(u,axis=1)-1))<1e-9
        assert np.linalg.norm(b)<9
        yield rec['case'],b,u
def power(F):
    # Solve the load equation via Newton on y+log(1+Ky)=log(F).
    L=np.log(F)
    y=L.copy()
    for _ in range(9):
        y-=(y+np.log1p(K*y)-L)/(1+K/(1+K*y))
    return (Vd*y)**2*1.e9/RL
def horner(z,coef):
    p=np.full_like(z,coef[-1])
    for c in coef[-2::-1]:
        p*=z
        p+=c
    return p
def eval_env(a,gradient=False):
    # Integrate the balanced series on Q envelope nodes using coefficients a=b*u*exp(i*phase).
    w=np.fft.ifft(a,n=Q,axis=-1)*Q
    z=abs(w)**2/4
    if gradient:
        # Derivative wrt the real aligned coefficients, ignoring a common factor of 1/2.
        return (np.fft.fft(horner(z,DCOEF)*w,axis=-1).real[...,:16])/Q
    return power(horner(z,COEF).mean(axis=-1))
def rf(a,q=300011):
    spectrum=np.zeros((a.shape[0],q//2+1),dtype=complex)
    spectrum[:,1457+J]=a
    return np.fft.irfft(spectrum,n=q,axis=1)*(q/2.)
def clipped(g,cap=1):
    # Exact maximizer of g @ u for g>0 and ||u||<=1, 0<=u_j<=sqrt(cap).
    g=np.maximum(g,0.)
    v=np.zeros_like(g)
    active=np.ones_like(g,dtype=bool)
    for _ in range(16):
        left=1-np.sum(v*v)
        if left<1e-14: break
        assert np.linalg.norm(g[active])>0
        s=math.sqrt(left)/np.linalg.norm(g[active])
        flag=active & (s*g>math.sqrt(cap))
        if not np.any(flag):
            v[active]=s*g[active]
            break
        v[flag]=math.sqrt(cap)
        active[flag]=False
    assert abs(v@v-1)<1e-10 and np.max(v*v)<cap+1e-10
    return v
def solve(b,init,cap=1):
    u=init
    for i in range(1,5001):
        s=clipped(b*eval_env(b*u,True),cap)
        err=np.linalg.norm(s-u)
        u=s
        if err<1e-10:break
    return u,i,err
def phase():
    Z=np.random.Generator(np.random.PCG64(SEED)).standard_normal((N,16))
    results=[]
    for tag,b,u in inputs():
        a=b*u
        base=eval_env(a)
        d0=np.max(abs(power(np.mean(np.exp(rf(a)),axis=-1))-base))
        print(tag,base,'aligned check',d0,flush=True)
        assert d0<1e-8
        for deg in SIGMAS:
            E=np.exp(1j*np.deg2rad(deg)*Z)
            pert=np.concatenate([eval_env(a[None,:,:]*block[:,None,:]) for block in np.array_split(E,16)])
            loss=100*(1-pert/base)
            err=np.max(abs(power(np.mean(np.exp(rf(a*E[0])),axis=-1))-pert[0]))
            assert err<1e-8 and np.min(loss)>-1e-9
            flip=np.sign(base[0]-base[1])*(pert[:,0]-pert[:,1])<0
            rec=dict(case=tag,sigma_deg=deg,N=N,flip_count=flip.sum(),flip_pct=flip.mean()*100,max_abs_check_nW=max(err,d0))
            for j,s in enumerate(['MRT','pair']):
                rec[s+'_base_nW']=base[j]
                rec[s+'_loss_p50_pct']=np.median(loss[:,j])
                rec[s+'_loss_p95_pct']=np.quantile(loss[:,j],.95)
            results.append(rec)
    save('phase.csv',results)
if __name__=='__main__':phase()
