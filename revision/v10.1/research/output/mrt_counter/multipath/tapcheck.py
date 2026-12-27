"""Convert rough multipath search hits into exact rational magnitude-squared links."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"mrt_recovery"))
from recovery import *
from fractions import Fraction as Q
import json
def parse(line):
    v=line.split()
    n=int(v[0]);p=float(v[1]);A,B,C,D,sel=map(int,v[2:7]);K=int(v[12])
    h=np.array(v[13:29],float)
    taps=np.array(v[29:],float).reshape(K,3)
    return n,p,A,B,C,D,sel,h,taps
def simplify(taps,k=1000):
    # exp(-i 2 π fstep tau) = (m−i n)/(m+i n), where n/m ≈ tan(π fstep tau).
    out=[]
    for t,c,d in taps:
        phi=math.pi*t/1600
        m,n=round(k*math.cos(phi)),round(k*math.sin(phi))
        out.append((m,n,round(k*c),round(k*d)))
    return out
def square(taps):
    h=[]
    for i in range(16):
        x=y=Q(0)
        for m,n,c,d in taps:
            a,b=Q(m*m-n*n,m*m+n*n),Q(-2*n*m,m*m+n*n)
            C,D=Q(int(c)),Q(int(d))
            for _ in range(i):C,D=C*a-D*b,C*b+D*a
            x+=C;y+=D
        h.append(x*x+y*y)
    return [a/max(h) for a in h]
def starts(b):
    a,b2,c=np.argsort(-b)[:3]
    se={'M':b,'P':pair(b)+.001,'S':I[a],'L':I[a]+.01,'13':unit(I[a]+I[c])+.001,'23':unit(I[b2]+I[c])+.001}
    for j in np.argsort(-b)[3:8]:se[f'{a}_{j}']=unit(I[a]+I[j])+.001
    return se
def test(b,rf=False):
    scores={}
    for key,q in starts(b).items():
        u,r=solve(b,q,cap=20000,tol=1.e-13,grid=256)
        d=diagnostics(b,u,rf)
        scores[key]=(d['dc_nW'],d['rho'],d['resid'],focus(u),np.round(u*1000).astype(int),d)
    k=max(scores,key=lambda x:scores[x][0])
    return k,loss(max(scores[j][0]for j in 'MPS'),scores[k][0]),scores
def load():
    for f in Path('.').glob('finds*.txt'):
        for line in f.read_text().splitlines():
            yield f,*parse(line)
if __name__=='__main__':
    for f,n,p,A,B,C,D,sel,h,taps in list(load())[:10]:
        b=level(h,p)
        k,l,sc=test(b)
        print(f,n,p,'alternate',k,'gap',l)
        for key in ['M','P','S',k]:print(key,*sc[key][:5])

