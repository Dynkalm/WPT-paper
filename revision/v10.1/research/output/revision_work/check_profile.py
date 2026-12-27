from pathlib import Path
import numpy as np, openpyxl,csv
p=Path('output/revision_work')
a=np.array(list(openpyxl.load_workbook('WPT-paper/baseline/H_fulldata_expt.xlsx').active.values))
d=a.max(1)/a.min(1)
r=(a.T/a.max(1)).T
def unit(A):
 return A / np.linalg.norm(A,axis=1)[:,None]
m=unit(r)
def ranks(x):
 return (x[:,None]>x).sum(1)+.5*(x[:,None]==x).sum(1)
def solve(level,Q):
 x=np.sqrt(100*10**((level-30)/10))/(.02586*1.05)
 u=m.copy()
 ids=np.arange(len(a))
 it=np.zeros(len(a),dtype=int)
 residuals=np.zeros(len(a))
 for k in range(5000):
  z=np.fft.ifft(x*r[ids]*u[ids],n=Q,axis=1)*Q
  t=abs(z)**2/4
  # I1(abs(z))/abs(z) without its constant 1/2
  f=np.ones(t.shape)
  for l in range(32,0,-1):
   f=1+t*f/(l*(l+1))
  g=r[ids]*np.fft.fft(z*f,axis=1).real[:,:16]
  v=unit(np.maximum(g,0))
  delta=np.linalg.norm(v-u[ids],axis=1)
  u[ids]=v
  it[ids]=k+1
  residuals[ids]=delta
  ids=ids[delta>1e-10]
  if len(ids)==0:break
 cos=np.sum(u*m,axis=1)
 print(level, Q, it.max(),residuals.max(),cos.min(),np.median(cos),cos.max(),np.sum(cos>=.99),np.corrcoef(ranks(cos),ranks(d))[0,1])
 return cos,it,residuals
out=[]
for level in (-15,-10):
 c,it,rho=solve(level,256)
 alt,_,_=solve(level,512)
 print('max abs change', abs(c-alt).max())
 for i in range(len(a)): out.append([f'W{i+1:02d}',level,d[i],c[i],it[i],rho[i]])
with open(p/'VNA_cos.csv','w',newline='') as fh:
 w=csv.writer(fh)
 w.writerow(['shape','dBm','range','cos_MRT_start_vs_SCP','it','final_step'])
 w.writerows(out)

