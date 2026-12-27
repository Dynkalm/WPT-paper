# Python 3.9+ standard library. All checks use integer arithmetic.
from math import isqrt

J = range(16)
B, D, R = 4000, 10**38, 10**6
b = [8000] + [800]*15
b[5] = 6597
for j in (7,10,14):
    b[j] = 6600
assert sum(z*z for z in b) < 16*B*B

def dot(a,b):
    return sum(x*y for x,y in zip(a,b))

def normalize(G):
    # Round toward zero with an upper denominator.
    d = isqrt(D*D*dot(G,G))+1
    return [D*D*g//d for g in G]

def evaluate(u):
    # F, ambient gradient, ambient Hessian, all at scale D.
    assert dot(u,u)<=D*D and min(u)>=0
    Z = D*B
    a = [b[i]*u[i] for i in J]
    A = [sum(a[j]*a[j+h] for j in range(16-h)) for h in J]
    S = [sum(a[j]*a[h-j] for j in J if 0<=h-j<16) for h in range(31)]
    # Powers of |Z(t)|^2/4 with factorial weights, exploiting symmetry.
    v = [D]
    p,q = [D]+[0]*30,[D//2]+[0]*30
    score = D
    for n in range(1,25):
        end=len(v)
        v = [sum(A[abs(h)]*v[abs(k-h)] for h in range(max(-15,k+1-end),min(15,k+end-1)+1))
             //(4*Z*Z*n*n) for k in range(end+15)]
        score += v[0]
        for h in range(min(31,len(v))):
            p[h] += v[h]//(n+1)
            q[h] += v[h]//((n+1)*(n+2))
    G = [b[i]*sum(a[j]*p[abs(i-j)] for j in J)//(2*B*Z) for i in J]
    minus = [sum(A[abs(l)]*q[abs(h-l)] for l in range(-15,16)) for h in J]
    plus = [sum(S[l]*q[abs(h-l)] for l in range(31)) for h in range(31)]
    H = [[b[i]*b[j]*(4*Z*Z*p[abs(i-j)]+minus[abs(i-j)]+plus[i+j])
          //(8*B*B*Z*Z) for j in J] for i in J]
    return score,G,H

def positive(M):
    # Fraction-free elimination. Positive leading minors certify positive definiteness.
    prev = 1
    for k in J:
        pivot = M[k][k]
        assert pivot>0
        for i in range(k+1,16):
            for j in range(i,16):
                v = M[i][j]*pivot-M[i][k]*M[k][j]
                M[i][j]=M[j][i]=v//prev
        prev=pivot

def step(u,tau):
    score,G,H = evaluate(u)
    S = dot(G,G)
    d = isqrt(R*R*S)//D
    assert d>1100000
    W = [dot(row,G) for row in H]
    # Y rounds R (I - GG'/S) H/D down, entry by entry.
    Y = [[R*(S*H[i][j]-G[i]*W[j])//(S*D) for j in J] for i in J]
    # The spectral norm of Y is below tau*d/1000.
    M = [[(tau*d)**2*(i==j)-10**6*dot(Y[i],Y[j]) for j in J] for i in J]
    positive(M)
    return normalize(G),score

def assert_near(u,v,n):
    assert sum((a-b)**2 for a,b in zip(u,v))*10**(2*n)<D**2

def verify():
    assert __debug__, "Run without -O to execute the certificate"
    centres=[]
    vals=[]
    for name,u,n in [('pure',[D]+[0]*15,0),('MRT',normalize(b),460),
                     ('uniform',[D//4]*16,460)]:
        for k in range(n):
            u,_=step(u,2000 if k==0 else 1050)
        v,f=step(u,980)
        assert_near(u,v,11)
        for w in centres:
            assert dot([a-c for a,c in zip(u,w)],[a-c for a,c in zip(u,w)])*10>D**2
        centres.append(u)
        vals.append(f)
        print(name,'F',f/D,'amplitudes',[round(a/D,9) for a in u],flush=True)
    assert vals[1]>vals[2]+D//10000
    assert vals[2]>vals[0]+D//1000
    print("PASS: three disjoint attracting neighborhoods")

if __name__=='__main__':
    verify()
