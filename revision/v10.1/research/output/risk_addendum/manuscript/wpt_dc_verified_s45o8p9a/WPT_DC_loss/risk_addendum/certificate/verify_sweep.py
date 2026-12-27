"""Verify each nominated >1% loss with integer interval arithmetic.
Read the nominated keys only. No archived terminal values enter any proof.
"""
from verify import ROOT, Q, certify, csv
from concurrent.futures import ProcessPoolExecutor
import time
def solve(row):
    with (ROOT/'stress_links.csv').open()as f:r=next(z for z in csv.DictReader(f) if z['link']==row['link'])
    gains=[Q(r['h'+str(j+1)])for j in range(16)]
    return certify(row['link'],gains,row['dbm'],'MRT',int(row['prefix']),None)
if __name__=='__main__':
    if not __debug__:raise ValueError('assertions required')
    from verify import D,N
    import math
    assert 2*N<197 and D*64*8**(2*N-1)*(2*N)<math.factorial(2*N-1)*(2*N-8)
    t=time.perf_counter()
    with (ROOT/'nominations.csv').open()as f:
        keys=[dict(link=r['link'],dbm=r['dbm'],prefix=r['prefix'])for r in csv.DictReader(f)]
    with ProcessPoolExecutor(3)as ex:
        data=list(ex.map(solve,keys))
    with (ROOT/'proof_sweep.csv').open('w',newline='')as f:
        w=csv.DictWriter(f,list(data[0]))
        w.writeheader()
        w.writerows(data)
    print('Integer-verified',len(data),'nominations in',round(time.perf_counter()-t,3),'seconds')

