from pathlib import Path
from math import sqrt,exp,log10
import csv,numpy as np
def read(p):
 return list(csv.DictReader(open('../../'+p+'.csv')))
def vec(row,prefix='h'):
 return np.array([float(row[prefix+str(j)])for j in range(1,17)])
def profile(h):
 q=(h/h.max())**2
 i=q.argmax()
 a,d=[],[]
 for k in range(1,16):
  e=q[:-k]*q[k:]/(2.-q[:-k]-q[k:])
  m=(1+((np.arange(16-k)!=i)&(np.arange(16-k)+k!=i)).astype(int))
  a.append(sum(e));d.append(sum(e*m*m))
 return q.sum(), np.sqrt(max(a)*max(d)),i,q
def val(R2,C,x):
 y=x*x*R2/4.
 z=1.
 for k in range(50,0,-1):z=1+z*y/(k*(k+2))
 return z*x*x*C/8.
if __name__=='__main__':
 h=[vec(r) for r in read('mrt_recovery/stress_links')]
 xx=np.array([10.*10**((-20+.1*k-30)/20)/.027153 for k in range(101)])
 a=[profile(v) for v in h]
 v=np.array([val(R,C,xx)for R,C,*_ in a])
 print(v.min(),v.max(),(v<1).sum(),(v<1).sum(axis=0))
 g=read('mrt_recovery/bank')
 m=np.array([float(r['MRT'])/float(r['tone'])for r in g]).reshape(v.shape)
 print('tone matches',((m-1)<1e-6).sum(),'miss', ((m<.99)&(v<1)).sum())
 print('57 stress sample',np.percentile(v[:,0],[0,5,10,25,50,75,90,95,100]))
 t=read('mrt_global/inputs')
 p=np.array([val(*profile(vec(r))[:2],sqrt(100*float(r['pmax_W']))/.027153)for r in t])
 print('pilot',sum(p<1),[r['id'] for r,i in zip(t,p) if i<1])

