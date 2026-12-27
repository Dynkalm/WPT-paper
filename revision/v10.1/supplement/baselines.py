"""Direct transmission and reference power comparisons for the 96-link sweep."""
import csv, numpy as np
from pathlib import Path
from hardware.robustness import power, Vd, rf
here=Path(__file__).resolve().parent
mag=np.loadtxt(here/'stress_links.csv',delimiter=',',skiprows=1)
rows=list(csv.DictReader(open(here/'sweep.csv')))
idx={int(a[0]):a[1:]/max(a[1:]) for a in mag}
groups=[]
for arow in rows:
 r=idx[int(arow['link'])]
 groups.append(r)
r=np.array(groups)
db=np.array([float(t['dbm']) for t in rows])
b=r*np.sqrt(100*10**((db-30)/10))[:,None]/Vd
ref=np.array([float(t['best_nW']) for t in rows])
results={}
for beta in (1,3):
 u=r**beta
 u/=np.linalg.norm(u,axis=1)[:,None]
 v=b*u
 w=np.fft.ifft(v,n=256,axis=1)*256
 tiny=power(np.mean(np.i0(abs(w)),axis=1))
 ix=np.arange(0,len(r),431)
 assert max(abs(tiny[ix]-power(np.exp(rf(v[ix])).mean(axis=1))))<1e-7
 loss=100*(1-tiny/ref)
 results[beta]=tiny
 print(beta,'min max median and count worse than 1%',loss.min(),loss.max(),np.median(loss),sum(loss>1))
 for j in (-20,-15,-10):
  print(j,np.median(loss[np.isclose(db,j)]),sum(loss[np.isclose(db,j)]>1))
print('SMF wins',sum(results[3]>results[1]))
with open(here/'direct.csv','w',newline='') as out:
 writer=csv.writer(out)
 writer.writerow(['link','dbm','MRT_direct_nW','SMF3_direct_nW','original_reference_nW'])
 writer.writerows(zip([t['link'] for t in rows],db,results[1],results[3],ref))
