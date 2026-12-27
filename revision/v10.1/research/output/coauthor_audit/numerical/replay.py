"""Rerun 9,696 cases with independent update, keeping the old challenger scores."""
from pathlib import Path
import os,csv,subprocess,sys,io
import numpy as np
here=Path(__file__).resolve().parent
root=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else here.parents[1]
def read(name):
 with (root/'mrt_recovery'/(name+'.csv')).open() as f: return list(csv.DictReader(f))
h=np.array([[float(a['h'+str(j+1)]) for j in range(16)] for a in read("stress_links")])
a=read("bank")
u=read("uniform")
assert len(a)==len(u)==9696
for i,q in enumerate(h):
 rng=np.random.default_rng(478901+i)
 delay=np.r_[0,np.sort(rng.uniform(0,900,9))]
 x=rng.normal(size=10)+1j*rng.normal(size=10)
 f=np.arange(16)*.000625
 v=abs(np.sum(np.exp(-2j*np.pi*f[:,None]*delay)*x,axis=1))
 assert np.max(abs(q-v))<3e-13
print('reconstructed all 96 ten-path links')
b=[]
for ix,(r,s) in enumerate(zip(a,u)):
 i,p=divmod(ix,101)
 assert i==int(r['link'])==int(s['link']) and (p-200)/10==float(r['dbm'])==float(s['dbm'])
 b.append(h[i]/h[i].max()*np.sqrt(.1*10**(float(r['dbm'])/10))/.027153)
b=np.array(b)
print("Peak bound (V)",max(np.linalg.norm(b,axis=1))*.027153,flush=True)
exe=here/('sweep_check.exe' if os.name=='nt' else 'sweep_check')
if 'reuse' not in sys.argv:
 payload=io.StringIO()
 np.savetxt(payload,b,fmt='%.17g')
 with (here/'independent.txt').open('w') as dest:
  subprocess.run([str(exe)],input=payload.getvalue(),stdout=dest,check=True,text=True)
raw=np.loadtxt(here/'independent.txt')
c=raw[:,::3]
take=lambda r,k:[float(z[k]) for z in r]
target=np.array([take(a,"MRT"),take(u,"uniform")]+[take(a,k)for k in ['tone','split','eight','restart']]).T
ref=np.maximum(np.maximum(take(a,'bank_nW'),take(a,'best_nW')),c.max(axis=1))
labels=['MRT','uniform','tone','split','eight','restart']
for j,k in enumerate(labels):
 d=100*abs(1-c[:,j]/target[:,j])
 print(k,"max fraction difference in %",max(d),"caps",sum(raw[:,3*j+2]>=60000),"max step",max(raw[:,3*j+1]),"median steps",np.median(raw[:,3*j+2]))
 print(k,"point",a[d.argmax()]['link'],a[d.argmax()]['dbm'])
ll=lambda col:100*(1-col/ref)
errs=ll(c[:,0])
print('MRT and uniform same miss set',np.array_equal(errs>1,ll(c[:,1])>1))
print('fractional dB step, samples, misses, links, worst')
for step in [50,10,5,2,1]:
 q=errs.reshape(96,101)[:,::step]
 print(step/10,q.size,(q>1).sum(),((q>1).sum(axis=1)>0).sum(),q.max())
best=c[:,0]
for j in [0,2,3,4,5]:
 best=np.maximum(best,c[:,j])
 e=ll(best)
 print("adding",labels[j],"over 1%, worst %, index, level",sum(e>1),e.max(),a[e.argmax()]['link'],a[e.argmax()]['dbm'])
print("MRT-only reference dependence, new reference relative to old",max(100*(1-np.array(take(a,"best_nW"))/ref)))
print("130-start bank alone trails combined reference by >0.1% on",sum(ll(np.array(take(a,'bank_nW')))>.1))
print("Worst MRT error compared to bank alone (%)",max(100*(1-c[:,0]/np.array(take(a,'bank_nW')))))
