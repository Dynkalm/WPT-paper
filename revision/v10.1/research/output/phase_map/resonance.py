"""Sufficient full-RF jump test at the local threshold. No optimizer or RF grid.
The sign proof uses exact rational interval endpoints. Run from this directory.
"""
from channel_map import Q,table,J,stability,db,conv,moments,D as SCALE
from math import sqrt
from itertools import product
from collections import Counter
import csv
def blocks(s,i):
    out={}
    for j in J:
        if i!=j: out.setdefault(abs(i-j),[]).append(j)
    def eta(b):
        if len(b)==1:return s[b[0]]
        a,c=[s[j]for j in b]
        return (a+c-2*a*c)/(1-a*c)
    return out,{d:eta(b)for d,b in out.items()}

def sign_test(s,i,lo,hi):
    B,h=blocks(s,i)
    a=max(h.values())
    crit=[d for d in B if h[d]==a]
    support=[j for d in crit for j in B[d]]
    def harmonics(indices):
        k=1457+i
        z=Counter()
        for signs in product([1,-1],repeat=len(indices)):
            n=abs(sum(e*(1457+j)for e,j in zip(signs,indices)))
            if n%k==0:z[n//k]+=1
        return z
    if any(harmonics(indices) for indices in product(support,repeat=3)):
        return 'cubic',crit[0],None,None
    # Scale every tilted product of odd degree by dividing it by x.
    # Then each moment is affine in 1/x^2. Check interval endpoints.
    def get(indices,X):
        m=[Q(1),a/2,1-a,a/2-4*(1-a)/X,1-4*a+24*(1-a)/X]
        return sum((w*m[n]for n,w in harmonics(indices).items()),Q(0))/2**len(indices)
    def enclose(indices):
        p,q=[get(indices,x*x) for x in (lo,hi)]
        return min(p,q),max(p,q)
    def calc(d):
        # Received-amplitude chart. Null vector on one critical lag.
        V=B[d];v={V[0]:Q(1)}
        if len(V)>1:v[V[1]]=(a/s[V[0]]-1)/(1-a)
        D=sum(v[j]**2/s[j]for j in V)
        assert all(t>0 for t in v.values())
        assert all((1-a/s[j])*v[j]+sum((1-a)*v[k]for k in V if k!=j)==0 for j in V)
        def tilt(deg,tail,idx):
            total=Q(0)
            for indices in product(V,repeat=deg):
                z=enclose(indices+tail)[idx]
                for j in indices:z*=v[j]
                total+=z
            return total
        # Raw quartic along V and feedback from the doubled lag.
        L=tilt(4,(),0)/24-D*tilt(2,(i,),1)/4+D**2*(1-a)/(8*hi**2)
        U=tilt(4,(),1)/24-D*tilt(2,(i,),0)/4+D**2*(1-a)/(8*lo**2)
        W=B.get(2*d,[])
        if W:
            assert h[2*d]<a
            def extra(idx):
                z=[max(Q(0),tilt(2,(j,),idx)/2)for j in W]
                # -K has diagonal a/s_j-1 and off diagonal -(1-a).
                g=[a/s[j]-1 for j in W]
                assert min(g)>0
                if len(W)==1:return z[0]**2/g[0]
                det=g[0]*g[1]-(1-a)**2
                assert det>0
                return (g[1]*z[0]**2+2*(1-a)*z[0]*z[1]+g[0]*z[1]**2)/det
            L+=lo**2*extra(0);U+=hi**2*extra(1)
        assert L<=U
        return L/D**2,U/D**2,d
    L,U,d=max(calc(d) for d in crit)
    return ('quartic' if L>0 else 'open'),d,L,U
def direction(s,i,lo,d):
    # Build an inexpensive challenger on the critical spacing and its double.
    # Floating point only chooses ratios, then exact integer tests validate each ray.
    b,h=blocks(s,i); a=h[d]; X=float(lo**2)
    V=b[d];W=b[2*d]
    v={V[0]:1.}
    if len(V)>1:v[V[1]]=float((a/s[V[0]]-1)/(1-a))
    den=sqrt(sum(v[j]**2/float(s[j])for j in V))
    v={j:z/den for j,z in v.items()}
    def m(j,k,p):
        z=0.
        for e,f,g in product([-1,1],repeat=3):
            num=abs(e*(1457+j)+f*(1457+k)+g*(1457+p))
            if num==1457+i:z+=float(a/2)
            if num==3*(1457+i):z+=float(a/2)-4*(1-float(a))/X
        return z/8
    t=[X*sum(v[j]*v[k]*m(j,k,l)for j in V for k in V)for l in W]
    g=[float(a/s[j]-1)for j in W]
    if len(W)==1:w=[t[0]/g[0]]
    else:
        c=float(1-a);det=g[0]*g[1]-c*c
        w=[(t[j]*g[1-j]+c*t[1-j])/det for j in (0,1)]
    assert min(w)>=0
    def coeff(ray):
        norm=sum(Q(z*z)/s[j] for j,z in enumerate(ray))
        a=[1];out=[SCALE];den=1
        for n in range(1,17):
            a=conv(a,ray);den*=norm
            out.append(sum(z*z for z in a)*SCALE*den.denominator//den.numerator)
        return out
    candidates=[]
    for k in range(1,71):
        u=k/100;ray=[0]*16;ray[i]=100000
        for j in V:ray[j]=round(ray[i]*u*v[j])
        for j,z in zip(W,w):ray[j]=round(ray[i]*u*u*z)
        candidates.append((coeff(ray),ray))
    def best(x):
        z=x*x/4;b=[SCALE]
        for n in range(1,17):b.append(b[-1]*z.numerator//(z.denominator*n*n))
        val,ray=max((sum(q*t for q,t in zip(A,b)),r)for A,r in candidates)
        return ray if val>moments(x)[1]*SCALE else None
    l=Q(0);r=lo;found=best(r)
    if not found:return None,None
    for _ in range(24):
        m=(l+r)/2;hit=best(m)
        if hit:r,found=m,hit
        else:l=m
    assert best(r)==found
    return r,' '.join(map(str,found))
def check(row):
    s=[Q(row['r2_'+str(j)])for j in J]
    name=row['name'];status='tie';d=i=lo=hi=l=u=None
    if s.count(1)==1:
        i=s.index(1)
        lo,hi=stability(s,i)
        if hi:
            status,d,l,u=sign_test(s,i,lo,hi)
        else:status='above range'
    x,ray=direction(s,i,lo,d) if status=='quartic' else (None,None)
    return dict(rival_x=x,received_ratios=ray,rival_dbm=db(x),name=name,status=status,leader=i,lag=d,low_x=lo,high_x=hi,
                approx_dBm=db(lo)if hi else '',coefficient_lower=l,coefficient_upper=u,approx_coeff=float(l)if l else '')
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Keep assertions enabled')
    inputs=table('peak/shapes.csv')
    rows=[check(row)for row in inputs]
    orig=next(t for t in rows if t['name']=='H45')
    swap=next(t.copy() for t in inputs if t['name']=='H45')
    swap['r2_6'],swap['r2_15']=swap['r2_15'],swap['r2_6']
    swap['name']='H45_swapped';item=check(swap)
    assert item['low_x']==orig['low_x'] and item['high_x']==orig['high_x']
    assert item['coefficient_upper']<0<orig['coefficient_lower']
    with open('order_check.csv','w',newline='')as f:
        w=csv.DictWriter(f,list(orig));w.writeheader();w.writerows([orig,item])
    with open('resonance.csv','w',newline='')as f:
        w=csv.DictWriter(f,list(rows[0]));w.writeheader();w.writerows(rows)
    print(Counter(t['status']for t in rows))
    for t in rows:
        if t['status']in ('cubic','quartic'):print(t['name'],t['status'],t['lag'],t['approx_dBm'],t['approx_coeff'],t['rival_dbm'],t['received_ratios'])
