import numpy as np, csv, math
from pathlib import Path
out=Path(__file__).resolve().parents[2]
links=np.array([[float(r['h'+str(i+1)])for i in range(16)] for r in csv.DictReader((out/'mrt_recovery/stress_links.csv').open())])
def norm(u):
 return u/np.linalg.norm(u)
def loss(f1,f2):
 def root(f):
  z=math.log(f)/2
  for i in range(10):z-=(z+math.log(1+3.394125*z)-math.log(f))/(1+3.394125/(1+3.394125*z))
  return z
 return (1-(root(f1)/root(f2))**2)*100
def evalb(b,u):
 v=b*u; d=np.convolve(v,v[::-1]); w=np.array([1.]);p=np.zeros(16);q=np.zeros(31);p[0]=1.;q[0]=.5;f=1.
 for k in range(1,15):
  w=np.convolve(w,d)/(4*k*k)
  f+=w[k*15]
  t=w[k*15:k*15+31]/(k+1)
  p+=t[:16];q[:len(t)]+=t/(k+2)
 j=np.arange(16)
 m=np.convolve(d,np.r_[q[:0:-1],q])[45:61]
 a=np.convolve(np.convolve(v,v),np.r_[q[:0:-1],q])[30:61]
 P=p[np.abs(j[:,None]-j)]
 G=b*(P@v)/2
 H=(4*P+m[np.abs(j[:,None]-j)]+a[j[:,None]+j])*np.outer(b,b)/8
 return f,G,H
def get(b,p,u=None,mx=300,show=False):
 if u is None:u=norm(b)
 R=np.linalg.norm(b)
 f2=np.i0(max(b))
 for k in range(mx):
  f,g,H=evalb(b,u)
  m=u@g
  P=np.eye(16)-np.outer(u,u)
  e=np.linalg.norm(P@g)
  a=np.linalg.eigvalsh(P@H@P)[-1]
  h=np.linalg.norm(P@H@u)
  d=u@H@u
  t=np.arange(1,250)*.0005;z=R*t
  l=m-2*(np.expm1(z)-z)/z**2*(a+h*t+t*t*d/4)
  if show and k in (0,1,2,4,8,16,32):print(k,loss(f,f2),e,a,m,max(l*t)/2,t[(l*t).argmax()])
  if max(l*t)>2*e:
   j=np.argmax(l*t>2*e)
   return k,loss(f,f2),loss(f+e**2/(2*l[j]),f2),t[j],m,a
  u=norm(g)
 return '-',loss(f,f2)
def calc(i,p):return links[i]/max(links[i])*10*10**((p-30)/20)/.027153
if __name__=='__main__':
 for row in csv.DictReader((out/'mrt_recovery/bank.csv').open()):
  if float(row['loss_one'])>1:
   i,p=int(row['link']),float(row['dbm'])
   b=calc(i,p)
   print(i,p,get(b,p,show=i==50))
