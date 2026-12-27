"""Independent high-precision consistency checks. screen.py supplies the proof enclosures.
Defaults to the original output root. Optionally pass a replacement path.
"""
from decimal import Decimal as D,getcontext
from collections import defaultdict
from pathlib import Path
from math import factorial
import sys,csv
assert __debug__
getcontext().prec=70
base=Path(__file__).resolve().parent
output=Path(sys.argv[1])if len(sys.argv)>1 else base.parents[1]
def rows(p):
 with p.open(encoding='utf-8-sig')as f:return list(csv.DictReader(f))
def archive(p):return rows(output/(p+'.csv'))
def here(p):return rows(base/(p+'.csv'))
def v(r,k):return [D(r[k+str(i)])for i in range(1,17)]
def moment(A,y):
 # f'(y)/A by Horner evaluation
 h=D(0)
 for n in range(97,0,-1):
  h=(h+1)*A*y/(n*(n+1))
 return 1+h
def factor(h,A,refined):
 q=[(a/max(h))**2 for a in h]
 i=q.index(1)
 if q.count(1)!=1:return D('Infinity')
 delta=[1-b for b in q]
 sums=[defaultdict(D),defaultdict(D)]
 for j in range(16):
  for k in range(j+1,16):
   a=q[j]*q[k]/(delta[j]+delta[k])
   sums[0][k-j]+=a
   sums[1][k-j]+=a if i in (j,k) else 4*a
 K=(max(sums[0].values())*max(sums[1].values())).sqrt()
 e=max(q[j]/delta[j] for j in range(16) if j!=i)*D(47)**195/(factorial(195)*(1-D(47)/196))
 R=sum(q)
 assert 4*A*R < 47**2
 if not refined:return K*(moment(A,R)-moment(A,D(1)))/(R-1)+e
 pars=[D(k)/8 for k in range(-7,9)]+[D(2)**k for k in range(1,9)]
 co=[(p,sum(a/(1+p*d) for a,d in zip(q,delta))) for p in pars]
 w=D(0)
 for ix in range(32):
  a=D(ix)/32;b=a+D(1)/32
  if a>max(delta):continue
  M=min(max(1+k*a,1+k*b)*c for k,c in co)
  assert M>1-a
  sec=(moment(A,M)-moment(A,1-a))/(M-(1-a))
  val=K*sec*(1-a/sum(delta))/moment(A,1-b)+e
  w=max(val,w)
  if w>1:break
 return w
fine=here('fine')
links={r['link']:v(r,'h')for r in archive('mrt_recovery/stress_links')}
bank={(r['link'],round(float(r['dbm']),1)):r for r in archive('mrt_recovery/bank')}
assert len(bank)==len(fine)==9696
for k in ('simple','refined'):
 scores=[]
 for link,h in links.items():
  rr=[r for r in fine if r['link']==link]
  assert len(rr)==101 and all(D(r['dbm'])==D(j-200)/10 for j,r in enumerate(rr))
  n=sum(int(r[k])for r in rr)
  assert all(int(r[k])==int(j<n)for j,r in enumerate(rr))
  for j in [n-1,n]:
   if j<0 or j>=len(rr):continue
   A=25*D(10)**((D(rr[j]['dbm'])-30)/10)/D('0.027153')**2
   value=factor(h,A,k=='refined')
   assert (value<1)==(j<n)
   if j<n:scores.append(value)
 covered=[bank[(r['link'],float(r['dbm']))]for r in fine if int(r[k])]
 print(k,len(covered),'of',len(fine),'points;',len(scores),'links; max passing factor',float(max(scores)))
 print('Worst MRT shortfall %',max(float(r['loss_one'])for r in covered),'worst tone discrepancy %',max(100*abs(float(r['tone'])/float(r['best_nW'])-1) for r in covered))
 assert max(float(r['loss_one'])for r in covered)<1e-8
 assert max(100*abs(float(r['tone'])/float(r['best_nW'])-1)for r in covered)<1e-8
for key in ['pilot','fresh']:
 src=archive('mrt_global/inputs') if key=='pilot'else [r for r in archive('mrt_recovery/assessment')if r['group']=='fresh']
 for r,y in zip(src,here(key),strict=True):
  if key=='pilot':
   h=v(r,'h')
   A=25*D(r['PT'])*max(h)**2/D('0.027153')**2
  else:
   h=v(r,'b')
   A=max(h)**2/4
  for k in ('simple','refined'):
   assert (factor(h,A,k=='refined')<1)==bool(int(y[k]))
 print(key,'matched',len(src),'rows')
print('PASS. Tested both sides of each fine threshold and all pilot and fresh rows independently.')
