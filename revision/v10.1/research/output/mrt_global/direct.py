"""Direct RF Taylor enclosure and a slow reference global search.

No envelope grid is used here. The search is a completeness safeguard, not
the fast verifier used for the pilot table. Its worst-case cost is exponential.
"""
from verify import *
import heapq
from itertools import count

def ray_bounds(row,ray,depth=0):
    # h*ray times a common scalar. Bound each exact amplitude by rational roots.
    T=10**(25+depth//4)
    p=Q(row['PT'])
    norm=sum(x*x for x in ray)
    assert norm>0 and min(ray)>=0
    sq=[(10*Q(row['h'+str(i+1)])*ray[i]*T/Q('0.027153'))**2*p/norm for i in J]
    assert sum(sq)<=(47*T)**2
    lo=[isqrt(z.numerator//z.denominator) for z in sq]
    hi=[x+1 for x in lo]
    h=up(sum(hi),T)
    K=2*h
    while 2*T*h**(K+1)>math.factorial(K+1):K+=1
    # At degree n convolve the one-sided envelope by a/2 and divide by n.
    # Taking the constant term of positive times negative powers recovers RF.
    def moment(a,upper):
        coeff=[np.array([T],dtype=object)]
        A=np.array(a,dtype=object)
        for k in range(1,K+1):
            raw=np.convolve(coeff[-1],A)
            coeff.append((raw+(2*T*k-1 if upper else 0))//(2*T*k))
        total=0
        for q in range(K//2+1):
            poly=coeff[q]
            total+=int(poly@poly)
            # More positive than negative factors. Include the reverse as well.
            for r in range(q+1,min(K-q,q+15*q//1457)+1):
                delta=1457*(r-q)
                size=len(poly)-delta
                total+=2*int(coeff[r][:size]@poly[delta:])
        return Q(total,T*T)
    return moment(lo,False),moment(hi,True)+Q(1,T)

def normalized_input(row):
    return [max(Q(0),Q(row['u'+str(i+1)])) for i in J]

def complete(row,tol=Q(1,100),limit=32,use_saved_cap=False):
    """Remove the node limit with limit=None. The target is relative DC loss."""
    if not (0<tol<1):raise ValueError
    _,b=bounds_b(row)
    ray=normalized_input(row)
    best=ray_bounds(row,ray)[0]
    assert best>1
    # Optional fast cap assumes this exact input row and verified companion data.
    cap=Q(sum(weights(b,49))+2,D)
    if use_saved_cap:
        for name in ['bounds.csv','search.csv','fixed.csv']:
            with (HERE/name).open() as f:
                for rec in csv.DictReader(f):
                    if rec['id']==row['id']:cap=min(cap,Q(int(rec['global_upper_D']),D))
    queue=[];counter=count()
    def add(l,h,d,U):
        nonlocal best,ray
        if ss(l)>1 or ss(h)<1:return
        mid=[x+y for x,y in zip(l,h)]
        f,g=ray_bounds(row,mid,d)
        if f>best:best=f;ray=mid
        z=Q(47,2)*sum((x-y)**2 for x,y in zip(l,h))
        if z<1:U=min(U,g/(1-z))
        if U>=best:heapq.heappush(queue,(-U,next(counter),l,h,d))
    add([Q(0)]*N,[Q(1)]*N,0,cap)
    n=0
    while queue:
        U=-queue[0][0]
        assert U>=best
        gap=1-((best-1)/(U-1))**2
        if gap<=tol or (limit is not None and n>=limit):return gap,ray,n
        _,_,l,h,d=heapq.heappop(queue)
        j=max(J,key=lambda i:h[i]-l[i])
        mid=(l[j]+h[j])/2
        a=h.copy();a[j]=mid
        c=l.copy();c[j]=mid
        add(l,a,d+1,U)
        add(c,h,d+1,U)
        n+=1
    raise ArithmeticError('No surviving maximizer')

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--id',type=int,default=1)
    p.add_argument('--limit',type=int,default=8,help='negative for no limit')
    p.add_argument('--tol',type=Q,default=Q('0.01'))
    p.add_argument('--check',action='store_true')
    p.add_argument('--saved',action='store_true',help='use supplied caps only with unmodified data')
    opts=p.parse_args()
    with (HERE/'inputs.csv').open() as stream:rows={int(r['id']):r for r in csv.DictReader(stream)}
    if opts.check:
        with (HERE/'bounds.csv').open() as stream:
            for result in csv.DictReader(stream):
                row=rows[int(result['id'])]
                lo,hi=ray_bounds(row,normalized_input(row))
                assert lo<=Q(int(result['global_upper_D']),D)
                assert hi>=Q(int(result['candidate_lower_D']),D)
                assert hi-lo<lo*Q(1,10**18)
        print('All 74 direct RF enclosures consistent.')
    else:
        gap,ray,n=complete(rows[opts.id],opts.tol,opts.limit if opts.limit>=0 else None,opts.saved)
        print('within' if gap<=opts.tol else 'open','splits',n,'DC loss upper (%)',float(gap*100))
        print('ray to normalize',*(str(x) for x in ray))
