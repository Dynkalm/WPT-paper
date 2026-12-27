"""Recompute the 36 spatial channel comparisons. Run with Python and NumPy."""
import csv
from pathlib import Path
import numpy as np
p=Path(__file__).resolve().parent
a=np.loadtxt(p/'magnitudes.csv',delimiter=',')
d=a.max(1)/a.min(1)
r=a/a.max(1)[:,None]
def unit(A):
 return A / np.linalg.norm(A,axis=1)[:,None]
m=unit(r)
def ranks(x):
 return (x[:,None]>x).sum(1)+.5*(x[:,None]==x).sum(1)
def env(b,u,Q,gradonly=False):
 z=np.fft.ifft(b*u,n=Q,axis=1)*Q
 t=abs(z)**2/4
 f=np.ones(t.shape)
 for l in range(32,0,-1): f=1+t*f/(l*(l+1))
 g=b*np.fft.fft(z*f,axis=1).real[:,:16]/(2*Q)
 if gradonly:return g
 h=np.mean(np.i0(abs(z)),axis=1)
 return np.log(h),g/h[:,None]
def raw(b,u,Q):
 z=np.zeros((len(u),Q//2+1),dtype=complex)
 z[:,1457:1473]=.5*b*u
 y=np.exp(Q*np.fft.irfft(z,n=Q))
 h=y.mean(axis=1)
 g=b*np.fft.rfft(y,axis=1).real[:,1457:1473]/Q
 return np.log(h),g/h[:,None]
def solve(b,Q):
 u=m.copy()
 ids=np.arange(len(a))
 it=np.zeros(len(a),dtype=int)
 for k in range(5000):
  v=unit(np.maximum(env(b[ids],u[ids],Q,True),0))
  delta=np.linalg.norm(v-u[ids],axis=1)
  u[ids]=v
  it[ids]=k+1
  ids=ids[delta>1e-10]
  if len(ids)==0:break
 assert len(ids)==0
 return u,it
out=[]
for level in (-15,-10):
 b=r*np.sqrt(100*10**((level-30)/10))/(.02586*1.05)
 u,it=solve(b,256)
 v,jt=solve(b,2048)
 c=np.sum(u*m,axis=1)
 L,g=env(b,u,256)
 R,G=raw(b,u,300011)
 delta=np.linalg.norm(u-v,axis=1)
 err=np.max(abs(g-G),axis=1)
 print(level,it.max(),c.min(),np.median(c),c.max(),np.sum(c>=.99),np.corrcoef(ranks(c),ranks(d))[0,1])
 print('max endpoint, log, gradient',delta.max(),np.max(abs(L-R)),err.max())
 for i in range(len(a)):out.append([f'W{i+1:02d}',level,d[i],c[i],it[i],jt[i],delta[i],abs(L[i]-R[i]),err[i]])
with open(p/'position_checks.csv','w',newline='') as fh:
 w=csv.writer(fh)
 w.writerow(['shape','dBm','range','cos_MRT_start_vs_SCP','it256','it2048','u2diff','L_absdiff','grad_inf_diff'])
 w.writerows(out)
