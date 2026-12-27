from pathlib import Path
import sys
sys.path.insert(0,str(Path('../mrt_recovery').resolve()))
from recovery import *
rng=np.random.default_rng(811)
def assess(r,x,a,c):
 b=r*x
 if np.argmax(r)!=0 or np.argsort(-r)[1]!=a or r[a]-r[c]<.001:return 0,None
 aa=[b,unit(I[0]+I[a])+.001,unit(I[0]+I[c])+.001]
 W=[solve(b,w,cap=225,grid=64,tol=2e-6,mask=65535)[1] for w in aa]
 d=solve(b,I[0],cap=0,grid=64)[1][0]
 if W[2][0]<=max(d,W[0][0],W[1][0])+5e-5:return 0,None
 W=[solve(b,w,cap=900,grid=128,tol=1e-7,mask=65535) for w in aa]
 u,v,y=[w[0] for w in W]
 j=max(d,W[0][1][0],W[1][1][0])
 z=W[2][1][0]
 res=max(w[1][1] for w in W[:2])
 if res>2e-4 or z<j:return 0,None
 raw=loss(dc(j),dc(z))
 return raw/((1+3000*res)*(1+.0004*max(w[1][3]for w in W[:2]))), (raw,res,focus(u),focus(v),focus(y))
def generate(n):
 elite=[]
 r=np.array([1,.8045,.7714,.0898,.1303,.8035,.1045,.0943,.1383,.1088,.7934,.1309,.1131,.0851,.1022,.1143])
 elite.append((.03,r,2.55,1,5))
 for k in range(n):
  t=min(len(elite)-1, int(rng.exponential(8))%len(elite))
  _,r,x,a,c=elite[t]
  y=r.copy()
  x=x*np.exp(rng.normal(0,.03))
  if x>5 or x<1.17:continue
  z=(x/2)**2
  m=math.sqrt(sum(z**j/math.factorial(j)**2/(j+1) for j in range(35))/np.i0(x))
  if rng.random()<.55:y[1:]*=m/math.sqrt(sum((((elite[t][2]/2)**2)**j)/math.factorial(j)**2/(j+1) for j in range(35))/np.i0(elite[t][2]))
  if rng.random()<.2:
   e,f=rng.choice(np.arange(1,8),2,replace=False)
   if len({e,f,2*e,2*f})==4:
    temp=y.copy()
    y[[a,c,2*a,2*c]]=rng.uniform(.09,.15,4)
    y[[e,f,2*e,2*f]]=temp[[a,c,2*a,2*c]]
    a,c=e,f
  if rng.random()<.6:
   y[1:]*=np.exp(rng.normal(0,.1,15))
   y[[a,c,2*a,2*c]]=r[[elite[t][3],elite[t][4],2*elite[t][3],2*elite[t][4]]]
  else:
   for j in rng.choice(np.arange(1,16),2,replace=False):
    y[j]=rng.uniform(.1,y[a]*.95)
  y[[a,c,2*a,2*c]]*=np.exp(rng.normal(0,.005,4))
  y[1:]=np.maximum(.065,y[1:]);y=np.round(y,4)
  x=round(x,3)
  s,extra=assess(y,x,a,c)
  if s>elite[0][0]:
   print(k,s,x,y.tolist(),a,c,extra,flush=True)
  if s>0 and (len(elite)<28 or s>elite[-1][0]):
   elite.append((s,y,x,a,c))
   elite.sort(key=lambda e:-e[0])
   elite=elite[:28]
generate(6500)
