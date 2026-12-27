"""Fresh direct-RF integration of old outputs. Preserves frequency order."""
from pathlib import Path
import sys,csv,json,math
import numpy as np
here=Path(__file__).resolve().parent
base=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else here.parents[1]
r6=base/'mrt_framework'/'study'
r4=base/'mrt_recovery'
def read(folder,name):
 with (folder/(name+'.csv')).open() as f:return list(csv.DictReader(f))
def vec(r,col):return np.array([float(r[col+str(i+1)]) for i in range(16)])
def direct(b,u,M=16384):
 # Shifted equidistant samples of the real RF input, using the actual harmonics.
 k=1457+np.arange(16)
 q=np.exp(1j*np.pi*k/M)
 c=np.zeros((len(b),M//2+1),dtype=complex)
 c[:,k]=M/2*q*b*u
 x=np.fft.irfft(c,axis=1)
 a=np.exp(x)
 F=a.mean(axis=1)
 G=b*(np.fft.rfft(a,axis=1)[:,k]*q.conj()).real
 G/=np.linalg.norm(G,axis=1,keepdims=True)
 d=np.linalg.norm(G-u,axis=1)
 l=np.zeros(len(F));h=np.full(len(F),64.)
 for _ in range(65):
  m=(l+h)/2
  good=(1+3.394125*m)*np.exp(m)<F
  l=np.where(good,m,l);h=np.where(good,h,m)
 return (l*.027153)**2*1e9/1600,d
def assess(b,u,dc,m=16384):
 assert np.min(u)>-1e-12
 print('max norm discrepancy',max(abs(np.linalg.norm(u,axis=1)-1)))
 ds=[];gs=[]
 for i in range(0,len(u),64):
  p,g=direct(b[i:i+64],u[i:i+64],m)
  ds.extend(p);gs.extend(g)
 d=100*abs(1-np.array(ds)/np.asarray(dc))
 print(len(d),'returns, max absolute relative DC discrepancy in %',max(d),'steps above 1e-6',sum(np.array(gs)>1e-6),flush=True)
 return np.array(ds),np.array(gs)
limit=16384
for n in range(1,256):
 if any(((1457*z-1472*(n-z)-1)//limit+1)*limit<=1472*z-1457*(n-z) and ((1457*z-1472*(n-z)-1)//limit+1)!=0 for z in range(n+1)):
  print("First possible RF alias degree at",limit,"is",n);break
case={r['name']:vec(r,'b') for r in read(r6,'inputs')}
r=read(r6,'outcomes')
b=np.array([case[z['name']]for z in r])
print('R6 100 problems, max S',max(np.linalg.norm(b,axis=1)))
u=np.array([vec(z,'u') for z in r])
p,g=assess(b,u,[float(z['nW']) for z in r])
cap=np.array([int(z['steps'])==8000 for z in r])
print('capped counts total, large step',sum(cap),sum(cap&(g>1e-6)))
print('direct RF maximum step on normal returns',max(g[~cap]))
print('direct RF maximum step on capped returns',max(g[cap]))
t=read(r6,'policies')
for field in ['guard','gain1','gain6','score6','dense','sparse','anchor']:
 gaps=[]
 for z in t:
  n=z['name'];w=case[n];idx=w.argmax()
  ids=[i for i,r0 in enumerate(r)if r0['name']==n]
  pairs=[i for i in ids if r[i]['seed']=='dense']
  if field=='gain1' or field=='gain6':
   pairs=sorted(pairs,key=lambda i:-w[int(r[i]['i'])]*w[int(r[i]['j'])])[:int(field[-1])]
  if field=='score6':pairs=sorted(pairs,key=lambda i:-float(r[i]['score']))[:6]
  if field=='anchor':pairs=[i for i in pairs if idx in (int(r[i]['i']),int(r[i]['j']))]
  if field=='guard':pairs=[]
  if field=='sparse':pairs=[i for i in ids if r[i]['seed']=='sparse']
  pp=max(p[ids[:2]+pairs])
  gaps.append(100*(1-pp/float(z['ref'])))
 print(field,sum(np.asarray(gaps)<=1e-5),max(gaps),flush=True)
r=read(r4,'fresh_mrt')
b=np.array([vec(z,'b')for z in read(r4,'assessment')if z['group']=='fresh'])
u=np.array([vec(z,'u') for z in r])
print('R4 fresh, max S',max(np.linalg.norm(b,axis=1)))
assess(b,u,[float(z['dc_nW'])for z in r],131072)
r=read(r4,'endpoints')
h={z['shape']:vec(z,'raw')for z in read(r4,'shapes')}
b=np.array([h[z['shape']]/max(h[z['shape']])*np.sqrt(.1*10**(float(z['dbm'])/10))/.027153 for z in r])
u=np.array([vec(z,'u') for z in r])
print("R4 six plus two")
assess(b,u,[float(z['dc_nW'])for z in r],65536)
