import numpy as np,os,sys,csv
from pathlib import Path
os.chdir(Path(__file__).resolve().parent/'data')
sys.path.insert(0,str(Path.cwd()/'hardware'))
from robustness import eval_env,rf,Vd
from hardware import series
d=[t for t in csv.DictReader(open('sweep.csv')) if float(t['loss_one'])>1]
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
v=[]
for a,n in [(r,12000),(pair,12000),(r**5,8),(r**5,12000),(r**5,0),(e,0)]:
 u,k=it(a,n); v.append(u)
 p=eval_env(b*u)
 print('iter',n,'median',np.median(k),'cap',np.sum(k==12000),'vs MRT',abs(p-saved("MRT")).max(),'vs restart',abs(p-saved("restart")).max(),'vs B',abs(p-B).max(),'indiv misses',sum(p<.99*B),'smf+tone misses',sum(np.maximum(p,saved('tone'))<.99*B),'with MRT+tone max loss',max(100*(1-np.maximum.reduce([p,saved('tone'),saved('MRT')])/B)),flush=True)
u,vv=v[:2]
w=np.where((saved('restart')>=saved('tone'))[:,None],vv,e)
A=np.stack((b*u,b*w),axis=1)
print('diff from reference',abs(eval_env(A[:,1])-B).max(),'MRT',abs(eval_env(A[:,0])-saved('MRT')).max(),flush=True)
np.save("../real39.npy",A)
for count in [32768]:
 for rd in [0,5,10,20]:
  P=np.vstack([series(rf(a.reshape(-1,16),count),rd).reshape(-1,2) for a in np.array_split(A,10)])
  gap=100*(1-P[:,0]/P[:,1])
  print(count,rd,'>1',sum(gap>1),'min med max',min(gap),np.median(gap),max(gap),flush=True)
Z=np.random.default_rng(3198).standard_normal((2048,16))
for deg in []:
 E=np.exp(1j*np.deg2rad(deg)*Z)
 P=np.concatenate([eval_env(A[:,None]*block[None,:,None,:]) for block in np.array_split(E,128)],axis=1)
 gap=100*(1-P[:,:,0]/P[:,:,1])
 print(deg,'>1 trial fraction',np.mean(gap>1),'trial winner fraction',np.mean(gap>0),'median>1',sum(np.median(gap,1)>1),'median wins',sum(np.median(gap,1)>0),'median med',np.median(np.median(gap,1)),flush=True)