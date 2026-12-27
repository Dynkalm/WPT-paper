import numpy as np,os,sys,csv
from pathlib import Path
os.chdir(Path(__file__).resolve().parent/'data')
sys.path.insert(0,str(Path.cwd()/'hardware'))
from robustness import eval_env,rf,Vd
from hardware import series
d=[t for t in csv.DictReader(open('sweep.csv'))]
mag=np.loadtxt('stress_links.csv',delimiter=',',skiprows=1)
h={int(a[0]):a[1:]/max(a[1:]) for a in mag}
r=np.array([h[int(t['link'])] for t in d])
b=r*np.sqrt(100*10**((np.array([float(t['dbm']) for t in d])-30)/10))[:,None]/Vd
ix=np.arange(len(d))
lead=np.argsort(-r,axis=1)[:,:2]
e=np.eye(16)[lead[:,0]]
pair=np.eye(16)[lead].sum(1)/np.sqrt(2)+1e-3
def un(x):return x/np.linalg.norm(x,axis=1)[:,None]
import robustness as rob
def it(u,n):
 rob.Q=128
 u=un(u);idx=ix.copy()
 steps=np.zeros(len(u),int)
 for k in range(n):
  z=b[idx]
  v=un(np.maximum(0,z*eval_env(z*u[idx],True)))
  err=np.linalg.norm(v-u[idx],axis=1)
  steps[idx]+=1;u[idx]=v;idx=idx[err>2e-11]
  if not len(idx):break
 rob.Q=256
 return u,steps
def saved(key):return np.array([float(t[key]) for t in d])
B=saved('best_nW')
def batch(u):
 u=un(u)
 idx=ix.copy()
 steps=np.zeros(len(u),int)
 for k in range(12000):
  chunks=[]
  for sel in np.array_split(idx,max(1,(len(idx)+511)//512)):
   z=b[sel]
   a=z*u[sel]
   w=np.fft.ifft(a,n=128,axis=-1)*128
   q=abs(w)**2/4
   f=np.ones_like(q)
   for j in range(16,0,-1):
    f*=q
    f*=1/(j*(j+1))
    f+=1
   v=un(np.maximum(0,z*np.fft.fft(f*w,axis=-1).real[:,:16]))
   err=np.linalg.norm(v-u[sel],axis=1)
   steps[sel]+=1;u[sel]=v;chunks.append(sel[err>2e-11])
  idx=np.concatenate(chunks)
  if k in [7,31,127,511,2047,11999] or not len(idx):
   P=np.concatenate([eval_env(y) for y in np.array_split(b*u,64)])
   print(k+1,'remaining',len(idx),'median updates',np.median(steps),'max',max(steps),'added over old B',max(100*(P/B-1)),flush=True)
   for label,y in [('smf',P),('smf and tone',np.maximum(P,saved('tone'))),('smf tone MRT',np.maximum.reduce([P,saved('tone'),saved('MRT')]))]:
    L=100*(1-y/B)
    print(label,'>1',sum(L>1),'new',sum((L>1)&(saved('loss_one')<=1)),'max',max(L),flush=True)
  if not len(idx):break
batch(r**5)
