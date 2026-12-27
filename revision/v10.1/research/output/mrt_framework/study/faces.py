"""Safe pruning of EXACTLY sparse starts. Exact integers, fixed nominal inputs only."""
from math import gcd,factorial
from fractions import Fraction as Q
import numpy as np,csv,itertools
J=range(16);D=10**20;K=30;S=10**32
groups={}
for i,j in itertools.combinations(J,2):
    d=gcd(1457+i,1457+j)
    groups[d]=groups.get(d,0)+1
def read(name):
    with open(name) as f:return list(csv.DictReader(f))
def vec(row,key):
    a=[Q(row[key+str(i+1)])*D for i in J]
    assert min(a)>=0
    return [int(x) for x in a]
def lower(b,v):
    # The normalized ray v is a fresh feasible competitor. Drop positive terms.
    z=[x*y for x,y in zip(b,v)]
    u=4*D**2*sum(y*y for y in v)
    q=[1];s=S;t=1
    for n in range(1,K+1):
        q=np.convolve(np.array(q,object),np.array(z,object))
        t*=u*n*n;s+=S*int(q@q)//t
    return s
def upper(b,d):
    a=[b[j]**2 for j in J if (1457+j)%d==0]
    # Adjacent members are uniformly spaced. Relabelling preserves equal sums.
    q=np.array([1],object);s=S;t=1
    for n in range(1,K+1):
        q=np.convolve(q,np.array(a,object));t*=4*D**2*n*n
        s+=(S*max(q)+t-1)//t
    # All terms of degree >2K, balanced or not
    tail=S*8**(2*K+1)*(2*K+2)
    den=factorial(2*K+1)*(2*K+2-8)
    return s+(tail+den-1)//den
if __name__=='__main__':
    print(groups);results=[]
    for r,v in zip(read('inputs.csv'),read('audit.csv'),strict=True):
        assert r['name']==v['name']
        b=vec(r,'b')
        assert all(Q(r['b'+str(i+1)])*D==b[i] for i in J)
        assert sum(x*x for x in b)<64*D**2
        f=lower(b,vec(v,'u'));m=lower(b,b)
        ub={d:upper(b,d) for d in sorted(groups) if d!=1}
        def count(x):return sum(groups[d] for d in ub if ub[d]<x)
        results.append(dict(name=r['name'],rawMRT=count(m),retained=count(f),floor_M=m,floor=f,**{'upper'+str(d):z for d,z in ub.items()}))
    with open('faces.csv','w',newline='') as f:
        w=csv.DictWriter(f,list(results[0]));w.writeheader();w.writerows(results)
    for col in ['rawMRT','retained']:print(col,sum(r[col] for r in results),sum(r[col]==38 for r in results))
