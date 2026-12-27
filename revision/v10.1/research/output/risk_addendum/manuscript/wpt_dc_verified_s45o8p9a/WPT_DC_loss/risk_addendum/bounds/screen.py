"""A channel-only sufficient condition for the absence of other local maxima.
Use Python 3.10+ with assertions enabled. All certification uses upward/downward
integers and rational arithmetic. See PROOF.md. No prior solver output is read.
"""
from pathlib import Path
from fractions import Fraction as Q
from math import isqrt,factorial
from decimal import Decimal,localcontext
from functools import lru_cache
from collections import Counter
from time import perf_counter
from itertools import accumulate
import csv,sys
base=Path(__file__).resolve().parent
output=Path(sys.argv[1]) if __name__=='__main__' and len(sys.argv)>1 else base.parents[1]
T=10**34
def ceil(a,b):return -(-a//b)
def up(x):return ceil(x.numerator*T,x.denominator)
def down(x):return (x.numerator*T)//x.denominator
def mul(a,b):return ceil(a*b,T)
def read(p):
 with (output/(p+'.csv')).open(encoding='utf-8-sig')as f:return list(csv.DictReader(f))
def itovec(r,p):return tuple(Q(r[p+str(i)])for i in range(1,17))
def write(name,rows):
 with (base/(name+'.csv')).open('w',newline='',encoding='utf-8')as f:
  w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
@lru_cache(None)
def drive(j):
 # j is the RF ceiling in tenths of a dBm. Integer proof p^100 >= 10^(j-300).
 assert -200<=j<=0
 with localcontext()as c:
  c.prec=50
  p=int(T*Decimal(10)**(Decimal(j-300)/100))+1
 assert p**100*10**(300-j)>=T**100
 return up(Q(25*p,T)/Q('0.027153')**2)
def fixed(h,pt):
 return up(Q(25)*pt*max(h)**2/Q('0.027153')**2)
def coeff(q,i):
 l=[];r=[]
 for k in range(1,len(q)):
  e=[q[j]*q[j+k]/(2-q[j]-q[j+k]) for j in range(len(q)-k)]
  l.append(sum(e));r.append(sum(a*(1 if i in (j,j+k) else 4)for j,a in enumerate(e)))
 C=up(max(l))*up(max(r))
 return isqrt(C)+1
class Screen:
 def __init__(self,h,sub=32):
  assert min(h)>0 and len(h)==16
  q=tuple((a/max(h))**2 for a in h)
  self.i=q.index(1)
  self.R2=up(sum(q))
  self.tie=q.count(1)>1
  if self.tie:return
  self.C=coeff(q,self.i)
  d=[1-a for a in q]
  self.tail=up(max(a/(1-a)for a in q if a<1)*Q(47**195,factorial(195))*Q(196,149))
  # Each slope k>-1 bounds Y by (1+kD) * sum_j q_j/(1+k delta_j).
  slopes=[Q(i,8)for i in range(-7,9)]+[Q(i)for i in (2,4,8,16,32,64,128,256)]
  lines=[(k,sum(a/(1+k*b)for a,b in zip(q,d)))for k in slopes]
  self.simple=[(self.C,self.R2,T,0)]
  self.slices=[]
  for j in range(sub):
   a=Q(j,sub);b=Q(j+1,sub)
   if a>max(d):continue
   y=min((1+k*(b if k>0 else a))*val for k,val in lines)
   self.slices.append((mul(self.C,up(1-a/sum(d))),up(y),up(1-a),down(1-b)))
 def ok(self,A,refine):
  if self.tie or mul(self.R2,4*A)>47**2*T:return False
  if self.tail>=T:return False
  for c,y,m,ml in self.slices if refine else self.simple:
   # numerator divided difference polynomials, scaled to avoid subtracting.
   # d_n=A^n*(y^n-m^n)/(y-m), size normalized by n!(n+1)!.
   # p_n=(A*m)^n/(n!(n+1)!).  r_n=(A*ml)^n/(n!(n+1)!).
   d=0;p=T;r=T;num=0;den=T
   for n in range(1,98):
    f=T*T*n*(n+1)
    d=ceil(A*(y*d+T*p),f)
    p=ceil(A*m*p,f)
    r=(A*ml*r)//f
    num+=d;den+=r
   if c*num>=(T-self.tail)*den:return False
  return True
def execute():
 assert __debug__
 start=perf_counter()
 levels=list(range(-200,-99))
 rows=[]
 for row in read('mrt_recovery/stress_links'):
  t=Screen(itovec(row,'h'))
  limits=[]
  for refined in (0,1):
   lo=-1;hi=len(levels)
   while lo+1<hi:
    j=(lo+hi)//2
    if t.ok(drive(levels[j]),refined):lo=j
    else:hi=j
   limits.append(lo)
  for j,a in enumerate(levels):
   rows.append(dict(link=row['link'],dbm=a/10,leader=t.i,simple=int(j<=limits[0]),refined=int(j<=limits[1])))
 write('fine',rows)
 print('Fine points',len(rows),'simple/refined',*[sum(r[k]for r in rows)for k in ('simple','refined')])
 print('Refined by dBm',sorted(Counter(r['dbm']for r in rows if r['refined']).items()))
 print('Fine screening seconds',perf_counter()-start,flush=True)
 for label,src in [('pilot','mrt_global/inputs'),('fresh','mrt_recovery/assessment')]:
  rr=[]
  for row in read(src):
   if label=='fresh'and row['group']!='fresh':continue
   h=itovec(row,'h' if label=='pilot'else 'b')
   A=fixed(h,Q(row['PT'])) if label=='pilot'else up(max(h)**2/4)
   s=Screen(h)
   rr.append(dict(id=row['id'],shape=row['shape'],level=row.get('level',row.get('dbm')),leader=s.i,simple=int(s.ok(A,0)),refined=int(s.ok(A,1))))
  write(label,rr)
  print(label,len(rr),'simple/refined',*[sum(r[k]for r in rr)for k in ('simple','refined')])
  print('Refined profiles',[(r['shape'],r['level'])for r in rr if r['refined']])
 print('Total seconds',perf_counter()-start)
if __name__=='__main__':execute()
