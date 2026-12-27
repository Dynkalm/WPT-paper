"""Trace a stationary sheet numerically. The proofs use separate programs."""
import numpy as np, math, csv
from itertools import product
T=np.arange(48)*(2*np.pi/48);U=np.arange(96)*(2*np.pi/96)
C=np.cos(T[:,None,None]+U[None,:,None]*np.arange(3)).reshape(-1,3)*[1,math.sqrt(.75),math.sqrt(.75)]
def jet(p):
    a,b,x=p
    Z,Za,Zb,Zab=[C@np.array([np.cos(i)*(j==b),np.sin(i)*np.cos(j),np.sin(i)*np.sin(j)]) for i,j in ((a,b),(a+np.pi/2,b),(a,b+np.pi/2),(a+np.pi/2,b+np.pi/2))]
    Zbb=-Z+np.cos(a)*C[:,0]; Zabb=-Za-np.sin(a)*C[:,0]
    zero=0*Z;w=np.exp(x*Z)/len(Z)
    grad=np.array([x*Za,x*Zb,Z])
    h=np.array([[-x*Z,x*Zab,Za],[x*Zab,x*Zbb,Zb],[Za,Zb,zero]])
    third={(0,0,0):-x*Za,(0,0,1):-x*Zb,(0,1,1):x*Zabb,(1,1,1):-x*Zb}
    for i in range(2):
        for j in range(i,2):third[i,j,2]=h[i,j]/x
    G=grad@w;H=(grad*w)@grad.T+h@w
    def D(i,j,k):
        z=grad[i]*grad[j]*grad[k]+h[i,j]*grad[k]+h[i,k]*grad[j]+h[j,k]*grad[i]
        return (z+third.get(tuple(sorted([i,j,k])),0))@w
    det=H[0,0]*H[1,1]-H[0,1]**2
    d=np.array([D(0,0,k)*H[1,1]+D(1,1,k)*H[0,0]-2*H[0,1]*D(0,1,k)for k in range(3)])
    single=np.exp(x*C[:,0])
    return w.sum(),G,H,det,d,(w.sum()-single.mean()),G[2]-(single*C[:,0]).mean()
def root(p,kind):
    p=np.array(p,float)
    for _ in range(18):
        f,g,h,d,v,z,q=jet(p)
        if kind=='curve':s=np.r_[0.,np.linalg.solve(h[:2,1:],g[:2])]
        else:s=np.linalg.solve(np.vstack([h[:2],v if kind=='birth' else np.r_[g[:2],q]]),np.r_[g[:2],d if kind=='birth' else z])
        p-=s
        if np.linalg.norm(s)<5e-11:break
    assert np.linalg.norm(s)<1e-6,p
    return p
def db(x):return 10*math.log10(10*(.027153*x)**2)
if __name__=='__main__':
    pp=[]
    for k,u in [('birth',[.3,.56,1.45]),('exchange',[.38,.645,1.605])]:
        p=root(u,k);pp.append(p)
        print(k,p.tolist(),db(p[-1]),'power',math.sin(p[0])**2,'jet',jet(p))
    a,b,x=pp[0]
    rows=[]
    for alist in (np.linspace(a,.015,65),np.linspace(a,.68,112)):
        t=pp[0]
        for alpha in alist:
            t=root([alpha,*t[1:]],'curve');a,b,x=t
            f,g,h,d,v,z,q=jet(t)
            assert x>0 and max(abs(g[:2]))<1e-10 and h[1,1]<0
            rows.append(dict(x=x,dbm=db(x),alpha=a,beta=b,off=math.sin(a)**2,Fdiff=z,det=d,Fbb=h[1,1]))
    with open('rf_curve.csv','w',newline='') as fp:
        w=csv.DictWriter(fp,list(rows[0]));w.writeheader();w.writerows(sorted(rows,key=lambda r:r['alpha']))
