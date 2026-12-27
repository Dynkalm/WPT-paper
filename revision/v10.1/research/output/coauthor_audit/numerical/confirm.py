"""Compare rerun integer trajectories and reconstruct the R4 DC loss floors.
Pass the root containing the original study directories as argument 1.
"""
from pathlib import Path
import json,sys,csv
from decimal import Decimal as D,getcontext,ROUND_FLOOR
from collections import Counter
import numpy as np
here=Path(__file__).resolve().parent
base=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else here.parents[1]
getcontext().prec=85
def read(folder,name):
 with (folder/(name+'.csv')).open() as f:return list(csv.DictReader(f))
def key(r):return r['shape'],r['start']
c={key(r):r for r in read(here,'certified')}
assert c=={key(r):r for r in read(base/'mrt_recovery','certified')}
assert len(c)==12
print('Twelve complete integer trajectory records matched')
def y(f):
 z=f.ln()/2
 for _ in range(18):z-=(z+(1+D('3.394125')*z).ln()-f.ln())/(1+D('3.394125')/(1+D('3.394125')*z))
 return z
def gap(hi,lo):
 return (100*(1-(y(hi)/y(lo))**2)).quantize(D('.00001'),rounding=ROUND_FLOOR)
for r in read(base/'mrt_recovery','guard'):
 name=r['shape']
 m=D(c[name,'MRT']['F_D'])/D('1e40')+D('1e-9')
 p=D(c[name,'pair']['F_D'])/D('1e40')-D('1e-9')
 x=D(10)*D(10)**((D(r['dbm'])-30)/20)/D('0.027153')
 i=t=D(1)
 for k in range(1,80):
  t*=x*x/(4*k*k)
  i+=t
 a,b=gap(m,p),gap(max(i,m),p)
 assert a==D(r['mrt_loss_floor_pct']) and b==D(r['guard_loss_floor_pct'])
 print(name, 'MRT and better of MRT/tone DC loss floors %',a,b)
study=base/'mrt_framework'/'study'
for name in ['basins','permuted','reverse','edge_distinct','anchor']:
 a=json.loads((here/(name+'.json')).read_text())
 b=json.loads((study/(name+'.json')).read_text())
 assert a==b
 print(name,'integer trajectory records matched')
for n in (['fallback_checked','triple_verified'] if '--extras' in sys.argv else []):
 source=base/'mrt_counter'
 if n=='fallback_checked':source=source/'checker'
 a=json.loads((here/(n+'.json')).read_text(encoding="utf-8-sig"))
 b=json.loads((source/(n+'.json')).read_text(encoding="utf-8-sig"))
 assert a==b
 print(n,'loss lower bound %',a['loss_percent_floor_e8']/1e8)
b=read(base/'mrt_recovery','bank')
u=read(base/'mrt_recovery','uniform')
v=np.loadtxt(here/'independent.txt')
for a in ['MRT','uniform']:
 k=[r for r in u if int(r[a+'_steps'])==60000]
 print(a,'cap hits',len(k),'largest observed loss %',max(float(r['M_loss' if a=='MRT' else 'U_loss']) for r in k))
print("130-start bank total capped",sum(int(r['caps']) for r in b))
ind=np.array([float(r['bank_nW'])for r in b])
s=v[:,0]/ind
print('Comparing rerun MRT to challenger bank alone',sum(s<.99),'misses; most',max(100*(1-s)),'percent')
print('Additional points above 1% for a cumulative policy',sum(np.max(v[:,[0,6,9,12]],axis=1)<.99*ind))
print('Worst gap to bank alone on short cumulative policy',max(100*(1-np.max(v[:,[0,6,9,12]],axis=1)/ind)))
