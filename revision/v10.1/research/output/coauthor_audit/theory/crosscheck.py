"""Independent direct RF checks for the WPT coauthor briefing.
Use Python 3.10+, NumPy. Run as python -B crosscheck.py /path/to/phase_map
Tests involve floating-point quadrature. They do not replace interval proofs.
"""
import csv,json,math,sys
from pathlib import Path
from fractions import Fraction as Q
import numpy as np
if not __debug__: raise ValueError("Enable assertions")
root=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).parent/"phase_map"
def read(name):
    with (root/name).open(encoding="utf-8-sig") as f:return list(csv.DictReader(f))
def gains(r):
    return np.sqrt([float(Q(r["r2_"+str(i)]))for i in range(16)])
bands={r["name"]:r for r in read("channel_map.csv")}
shapes={r["name"]:gains(r) for r in read("peak/shapes.csv")}
assert len(bands)==len(shapes)==68
k=1457+np.arange(16)
m=65536
t=(np.arange(m)+.5)*(2*np.pi/m)
C=np.cos(np.outer(k,t))
# Direct differentiation under the RF integral. An FFT uses no Bessel recurrence.
idx=np.r_[k, (k[:,None]+k).ravel(),abs(k[:,None]-k).ravel()]
phase=np.exp(-1j*idx*np.pi/m)
def hessian(b,u):
    w=np.exp((b*u)@C)
    h=np.fft.rfft(w)
    a=((h[idx]*phase).real/h[0].real)
    g=a[:16]*b
    H=.5*(a[16:272]+a[272:]).reshape(16,16)*np.outer(b,b)
    return w.mean(),g,H-(g@u)*np.eye(16)
a=[];null=[];c=0
for label,r in shapes.items():
    row=bands[label]
    if not row['x_unstable']:continue
    x=float((Q(row['x_stable'])+Q(row['x_unstable']))/2)
    i=np.argmax(r); u=np.eye(16)[i];b=x*r
    F,g,H=hessian(b,u)
    J=np.delete(np.arange(16),i)
    eta=2*g[i]/x**2
    block=H[np.ix_(J,J)]*2/x**2
    expected=np.diag(r[J]**2-eta)
    expected+=np.outer(r[J],r[J])*(1-eta)*(J[:,None]+J==2*i)
    a.append(np.max(abs(block-expected)))
    null.append(abs(np.linalg.eigvalsh(block)[-1]))
    for y,direction in ((.9999*x,-1),(1.0001*x,1)):
        _,_,M=hessian(y*r,u)
        assert np.linalg.eigvalsh(M[np.ix_(J,J)])[-1]*direction>0
    c+=1
print("Finite leader thresholds checked",c,"max block error",max(a),"max residual eigenvalue",max(null))
assert c==63 and max(a)<1e-9 and max(null)<1e-9
event=json.loads((root/"rf_events.json").read_text())
for name in ["birth","exchange"]:
    alpha,beta,x=[sum(pair)/(2*event["scale"])for pair in event[name]["root"]]
    u=np.zeros(16)
    u[[1,7,13]]=[math.cos(alpha),math.sin(alpha)*math.cos(beta),math.sin(alpha)*math.sin(beta)]
    F,g,H=hessian(x*shapes["Triplet"],u)
    P=np.eye(16)-np.outer(u,u);res=np.linalg.norm(P@g)
    Q1=np.linalg.qr(u[:,None],mode="complete")[0][:,1:]
    top=np.linalg.eigvalsh(Q1.T@H@Q1)[-1]
    gap=F-np.exp(x*C[1]).mean()
    print(name,"stationarity",res,"largest curvature",top,"F minus leader",gap)
    assert res<1e-10
    if name=="birth":assert abs(top)<1e-10 and gap<0
    else:assert top<0 and abs(gap)<1e-10
for name,db in [('simulated',-6),('archived',-5),('constructed',-3)]:
    rows=[r for r in read("peak/shapes.csv")if r["group"]==name]
    for r in rows:
        x=Q(bands[r["name"]]["x_joint"])
        assert (10*Q("0.027153")**2*x*x)**10 < Q(10)**db
    print(name,len(rows),"lower endpoint sufficient at",db,"dBm")
for name in ["W13","W36","H45","Triplet","E","W19"]:
    row=bands[name]
    tag=next(r for r in read("resonance.csv")if r['name']==name)
    x=min([float(Q(z)) for z in [row['x_rival'],tag['rival_x']]if z])
    y=float(Q(row['x_stable']))
    assert x<y
    print(name,"rival beats stable leader inside",10*math.log10(10*(.027153*x)**2),10*math.log10(10*(.027153*y)**2),"dBm")
# Separate check for the original continuous-time exclusion. Bound the remaining
# I0 series from above and exp(0.95*S) by a positive partial sum from below.
S=Q("46.59")
D=Q("0.027153")
assert 16*100*Q(1,1000)<D*D*S*S
z=S*S/4
A=sum(z**n/math.factorial(n)**2 for n in range(101))
U=A+(z**101/math.factorial(101)**2)/(1-z/102**2)
B=sum((Q("0.95")*S)**n/math.factorial(n) for n in range(201))
assert U<B
print("Rigorous I0(46.59) / exp(0.95*46.59) upper, shown approximately",float(U/B))
print("log I0(46.59) / 46.59 approx", math.log(float(U))/46.59)

# Re-evaluate the shape matrices through a direct eigensolve, independent
# of the rank-one scalar replacement used by the original proof.
orig={r["shape"]:r for r in read("onset/gains.csv")}
diff=[]
for row in read("onset/thresholds.csv"):
    r=np.array([float(orig[row["shape"]]["r"+str(i)])for i in range(16)])
    r/=r.max();d=1-r*r
    if (d==0).sum()>1:
        assert float(row['x_closed'])==0
        continue
    bound=max(d)
    for lag in range(1,16):
        a,b=d[:-lag],d[lag:]
        w=r[:-lag]*r[lag:]/np.sqrt(a+b)
        C=np.diag(2*a*b/(a+b))+2*np.outer(w,w)
        bound=max(bound,np.linalg.eigvalsh(C)[-1])
    x=4/math.sqrt(bound+4*(r@r)/3)
    diff.append(x-float(row["x_closed"]))
assert min(diff)>-1e-11 and max(diff)<1.01e-10
print("Direct threshold matrices",len(diff), "largest difference",max(diff))
print("PASS")
