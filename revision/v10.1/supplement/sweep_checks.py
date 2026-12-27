"""Section VI. Warm starts, series resistance and phase errors on the stored sweep.

Run with Python 3.10+ and NumPy. All powers are in nW. Output files are written
next to this script. Inputs are the original sweep.csv and stress_links.csv.
"""
import csv
import sys
from pathlib import Path
import numpy as np

folder = Path(__file__).resolve().parent
sys.path.insert(0, str(folder / "hardware"))
from robustness import Vd, eval_env, rf, power
from hardware import series

def rows(name):
    with (folder / name).open(encoding="utf-8-sig",newline="") as f:
        return list(csv.DictReader(f))

def write(name, records):
    with (folder / name).open("w", newline="") as f:
        out=csv.DictWriter(f, fieldnames=list(records[0]))
        out.writeheader()
        out.writerows(records)

def normalize(u):
    return u/np.linalg.norm(u,axis=1,keepdims=True)

def ascent(b, start):
    """Gradient of the balanced exponential average, up to a scalar per row."""
    u=normalize(start)
    live=np.arange(len(b))
    steps=np.zeros(len(u),dtype=int)
    at_eight=None
    for k in range(12000):
        ongoing=[]
        for idx in np.array_split(live, max(1,(len(live)+511)//512)):
            z=b[idx]
            w=np.fft.ifft(z*u[idx],n=128,axis=1)*128
            q=abs(w)**2/4
            f=np.ones_like(q)
            for j in range(32,0,-1):
                f*=q
                f*=1/(j*(j+1))
                f+=1
            grad=z*np.fft.fft(f*w,axis=1).real[:,:16]
            v=normalize(np.maximum(grad,0))
            step=np.linalg.norm(v-u[idx],axis=1)
            steps[idx]+=1
            u[idx]=v
            ongoing.append(idx[step>2e-11])
        live=np.concatenate(ongoing)
        if k==7:
            at_eight=u.copy()
        if not len(live):
            break
    capped=np.zeros(len(b),dtype=int)
    capped[live]=1
    return u,at_eight,steps,capped

def score(b,u):
    return np.concatenate([eval_env(a) for a in np.array_split(b*u,max(1,len(b)//128))])

def loss(p,ref):
    return 100*(1-p/ref)

data=rows("sweep.csv")
assert len(data)==9696
links=np.loadtxt(folder/"stress_links.csv",delimiter=",",skiprows=1)
shapes={int(z[0]): z[1:]/max(z[1:]) for z in links}
r=np.array([shapes[int(d["link"])] for d in data])
def col(s):
    return np.array([float(t[s]) for t in data])

b=r*np.sqrt(100*10**((col("dbm")-30)/10))[:,None]/Vd
B=col("best_nW")
base=np.maximum(col("MRT"),col("tone"))
sel=np.flatnonzero(col("MRT")<.99*B)
assert len(sel)==39
print("Supplementary caps, points affected:",int(col("caps").sum()),np.count_nonzero(col("caps")),flush=True)

def smf_test():
    full,eight,steps,cap=ascent(b,r**5)
    out=[dict(link=t["link"],dbm=t["dbm"],steps=steps[i],capped=cap[i]) for i,t in enumerate(data)]
    for label,u in (("eight",eight),("full",full)):
        p=score(b,u)
        assert np.max(p/B)<1+1e-10
        for key,q in (("SMF",p),("tone_SMF",np.maximum(col("tone"),p)),("MRT_tone_SMF",np.maximum(base,p))):
            L=loss(q,B)
            print(label,key,"misses, max %, original misses remaining:",sum(L>1),max(L),sum(L[sel]>1),flush=True)
            for j,a in enumerate(out):
                a[label+"_"+key+"_loss_pct"]=L[j]
                a[label+"_SMF_nW"]=p[j]
    print("Median updates, capped:",np.median(steps),sum(cap),flush=True)
    write("smf5.csv",out)

def fixed_waveforms():
    rr=r[sel]
    bb=b[sel]
    order=np.argsort(-rr,axis=1)[:,:2]
    tone=np.eye(16)[order[:,0]]
    pair=np.eye(16)[order].sum(1)/np.sqrt(2)+1e-3
    m,_,nm,cm=ascent(bb,rr)
    p,_,npair,cp=ascent(bb,pair)
    takepair=col("restart")[sel]>=col("tone")[sel]
    c=np.where(takepair[:,None],p,tone)
    A=np.stack((bb*m,bb*c),axis=1)
    P=eval_env(A)
    assert max(abs(P[:,0]-col("MRT")[sel]))<1e-9
    assert max(abs(P[:,1]-B[sel]))<1e-6
    print("Maximum nominal discrepancy (nW), pair caps:",max(abs(P[:,1]-B[sel])),sum(cp),flush=True)
    log=[]
    for i,k in enumerate(sel):
        row=dict(link=data[k]["link"],dbm=data[k]["dbm"],alternative="pair" if takepair[i] else "tone",
                 mrt_steps=nm[i],mrt_cap=cm[i],pair_steps=npair[i],pair_cap=cp[i],
                 mrt_nW=P[i,0],alternative_nW=P[i,1],reference_nW=B[k])
        for name,a in (("b",bb),("MRT",m),("alternative",c)):
            row.update({name+str(j):x for j,x in enumerate(a[i])})
        log.append(row)
    write("fixed39.csv",log)
    return A

def hardware_tests(A):
    results=[]
    def report(kind,level,gap,check):
        gap=gap.reshape(len(A),-1)
        med=np.median(gap,axis=1)
        print(kind,level,"min, median of medians, above 1%, RF check:",gap.min(),np.median(med),int(np.sum(gap>1)),check,flush=True)
        for i,k in enumerate(sel):
            results.append(dict(link=data[k]["link"],dbm=data[k]["dbm"],test=kind,level=level,
                draws=gap.shape[1],above_one=int(sum(gap[i]>1)),min_gap_pct=min(gap[i]),
                median_gap_pct=med[i],max_gap_pct=max(gap[i]),level_max_RF_difference_nW=check))
    for rd in [0,5,10,20]:
        def run(n):
            return np.vstack([series(rf(a.reshape(-1,16),n),rd).reshape(-1,2) for a in np.array_split(A,10)])
        P=run(65536)
        err=np.max(abs(P-run(131072)))
        assert err<1e-8
        report("series_ohm",rd,loss(P[:,0],P[:,1]),err)
    Z=np.random.default_rng(3198).standard_normal((2048,16))
    for deg in [5,10,20]:
        E=np.exp(1j*np.deg2rad(deg)*Z)
        P=np.concatenate([eval_env(A[:,None]*block[None,:,None,:]) for block in np.array_split(E,128)],axis=1)
        direct=power(np.mean(np.exp(rf((A*E[0]).reshape(-1,16),65536)),axis=1)).reshape(-1,2)
        err=np.max(abs(direct-P[:,0,:]))
        assert err<1e-8
        report("phase_deg",deg,loss(P[:,:,0],P[:,:,1]),err)
    write("sensitivity39.csv",results)

if __name__=="__main__":
    smf_test()
    hardware_tests(fixed_waveforms())
