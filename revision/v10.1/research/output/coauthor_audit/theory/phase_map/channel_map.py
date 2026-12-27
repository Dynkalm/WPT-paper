"""Channel-specific thresholds and guaranteed single-tone vulnerability intervals.
Examples: python -B channel_map.py Triplet   or   python -B channel_map.py --table
Use --gains with 16 positive amplitudes in increasing frequency order for a new shape.
"""
from fractions import Fraction as Q
from math import log10,log,sqrt,pi,exp,ceil
from pathlib import Path
import argparse,csv,json
from onset.onset import low_squared
from peak import band
from collections import Counter
D=10**48
J=range(16)
def table(f):
    with open(f)as h:return list(csv.DictReader(h))
def db(x):
    return 10*log10(10*(.027153*float(x))**2) if x else ''
def up(a,b):return -((-a)//b)
def moments(x):
    # Interval I0 and sum w_n/(n+1). The omitted remainder is below 2 w_99.
    z=x*x/4;a=z.numerator;b=z.denominator
    l=h=f=g=p=q=D
    for n in range(1,99):
        t=b*n*n;l=l*a//t;h=up(h*a,t)
        f+=l;g+=h;p+=l//(n+1);q+=up(h,n+1)
    return f,g+2*up(h*a,b*99**2),p,q+2*up(h*a,b*99**2)
def stability(s,i):
    # local loss when 2 I1/(x I0) drops below top
    top=max((s[j] if 2*i-j not in J else
        (s[j]+s[2*i-j]-2*s[j]*s[2*i-j])/(1-s[j]*s[2*i-j]))for j in J if j!=i)
    def sign(x):
        f,g,p,q=moments(x)
        if p>top*g:return 1
        if q<top*f:return -1
        return 0
    if sign(Q(12))==1:return Q(12),None
    l=Q(0);h=Q(12)
    assert sign(h)==-1
    for _ in range(39):
        m=(l+h)/2;t=sign(m)
        if t==0:break
        if t==1:l=m
        else:h=m
    return l,h
def conv(a,b):
    c=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b):
                if y:c[i+j]+=x*y
    return c
def rivals(s):
    # k strongest, ties in index order. We test the normalized channel on each subset.
    scale=10**15;order=sorted(J,key=lambda i:-s[i])
    for k in range(2,17):
      for weight in ([1] if k==2 else [1,2,3,5,8]):
        # Multiply the leading coefficient by weight before normalizing.
        a=[int(s[j]*scale) if j in order[:k] else 0 for j in J]
        a[order[0]]=weight*scale
        mass=sum(ceil(s[j]*scale) for j in order[:k])+(weight*weight-1)*scale
        v=[1];den=1;coef=[D]
        for n in range(1,27):
            v=conv(v,a);den*=scale*mass
            coef.append(sum(i*i for i in v)*D//den)
        yield (k,weight),coef
def witness(s,limit):
    # Only a positive comparison is used. No reliance on a failed test.
    x=limit
    if x==0:return None,None
    cand=list(rivals(s))
    def best(x):
        _,f,_,_=moments(x)
        w=[D];z=x*x/4
        for n in range(1,27):w.append(w[-1]*z.numerator//(n*n*z.denominator))
        a,k=max((sum(u*v for u,v in zip(w,c)),k)for k,c in cand)
        return k if a>D*f else 0
    k=best(x)
    if k==0:return None,None
    lo=Q(0)
    for _ in range(20):
        mid=(lo+x)/2;t=best(mid)
        if t:k=t;x=mid
        else:lo=mid
    assert best(x)==k
    return x,k
def shape(r,use,stored):
    name=r['name'];s=[Q(r['r2_'+str(i)])for i in J]
    assert max(s)==1 and min(s)>0
    R=sqrt(float(sum(s)));peak=1/(R*.027153)
    m=R/sqrt(float(min(s)));w=log(2*pi*exp(.5)*1472*m)
    asym=4*m*m*(w+log(2*w))**2
    info=dict(name=name,group=r['group'],R=R,x_1V=peak,dbm_1V=db(peak),S_high_conservative=asym)
    if s.count(1)==1:
        i=s.index(1);closed,sharp,_,_=low_squared(s)
        l,h=stability(s,i)
        wit,k=witness(s,l)
        assert not wit or sharp<wit<=l
    else:i='tie';closed=sharp=h=l=wit=k=None
    hi=stored[name]['lower'] if name in stored else None
    if use:
        band.stem='uniform'
        row,c=band.run(r)
        hi=row['lower'] if c else None
        if c:band.write('custom_cells.csv',c)
    for key,z in [('closed',closed),('series',sharp),('rival',wit),('stable',l),('unstable',h),('joint',hi)]:
        info['x_'+key]=str(z) if z else ''
        info['dBm_'+key]=db(z)
    info['leader']=i;info['rival_k']=k[0] if k else '';info['rival_weight']=k[1] if k else ''
    if wit and l>wit:
        info['proved_width_dB']=20*log10(float(l/wit))
    else:info['proved_width_dB']=''
    return info
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Keep assertions enabled')
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('name',nargs='?',default='Triplet')
    ap.add_argument('--table',action='store_true')
    ap.add_argument('--gains',nargs=16,type=Q)
    ap.add_argument('--compute-high',action='store_true')
    args=ap.parse_args()
    stored={r['name']:r for r in table('peak/uniform_summary.csv')}
    rows={r['name']:r for r in table('peak/shapes.csv')}
    if args.gains:
        assert min(args.gains)>0 and not args.table
        todo=[dict(name='custom',group='user',**{'r2_'+str(i):str((v/max(args.gains))**2) for i,v in enumerate(args.gains)})]
    elif args.table:todo=list(rows.values())
    else:todo=[rows[args.name]]
    if args.table and not args.compute_high:
        from concurrent.futures import ProcessPoolExecutor
        from itertools import repeat
        with ProcessPoolExecutor(4) as pool:
            results=list(pool.map(shape,todo,repeat(False),repeat(stored)))
    else:results=[shape(r,args.compute_high,stored)for r in todo]
    if args.table:
        with open('channel_map.csv','w',newline='') as f:
            w=csv.DictWriter(f,list(results[0]));w.writeheader();w.writerows(results)
        print('Proved overlap',Counter(r['group']for r in results if r['proved_width_dB']))
    else:print(json.dumps(results[0],indent=2))
