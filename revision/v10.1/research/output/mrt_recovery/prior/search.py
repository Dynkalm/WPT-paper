"""Optional best-first subdivision for inconclusive cases. See README.md."""
from verify import *
import heapq
from itertools import count

def ceiling_mu(b,m,f):
    # For n>=99, sum 2n q_n <= 1/D by comparison with the scalar series at 47.
    q=weights(b,m)
    return min(2*k*D+up(D*(1+sum(2*(n-k)*q[n] for n in range(k+1,99))),f)
               for k in range(99))

def node(b,m,lo,hi,mu,ma,U,v,w,fw,rounds):
    for _ in range(rounds):
        t=tighten(b,lo,hi,mu,m)
        if t is None:return
        l,h,mu,mx,fh=t
        ma=min(mx,ma)
        if mu>ma:return
        # At a maximum, u_i^2 >= max(0,(b_i^2-2*ma)/ma^2).
        l=[max(l[i],isqrt(max(0,b[i]**2-2*ma*D)*D**2)//ma) for i in J]
        if any(x>y for x,y in zip(l,h)) or ss(l)>D**2:return
        U=min(fh,U)
        if (lo,hi)==(l,h):break
        lo,hi=l,h
    # Bound the loss from the incumbent and a second, local center.
    z=up(ma*distance2(lo,hi,v,w),2*D**2)
    U=min(U,exp_upper(fw,z))
    return U,lo,hi,mu,ma

def check(row,budget=128,m=49,rounds=4,ppm=10000):
    if budget<1 or rounds<1 or not (0<ppm<1000000):raise ValueError
    B,b=bounds_b(row)
    vs=[row["u"+str(i+1)] for i in J]
    v,w=direction(vs)
    original=bounds(B,v,0)
    best=original;best_ray=vs
    f0=bounds(b,v,m)[0];fw=bounds(b,w,m)[1]
    lo,hi,mu,U=initial(b,f0,m)
    ma=ceiling_mu(b,m,f0)
    serial=count()
    nodes=[]
    def add(l,h,ml,mh,U,k):
        res=node(b,m,l,h,ml,mh,U,v,w,fw,k)
        if not res:return
        val,*data=res
        if val>=f0:heapq.heappush(nodes,(-val,next(serial),*data))
    add(lo,hi,mu,ma,U,28)
    used=0
    target=dc_interval(best)[0]**2*10**6
    while nodes:
        ub=-nodes[0][0]+1
        if ub<best:raise ArithmeticError("Invalid bound")
        if used>=budget or target >= (10**6-ppm)*dc_interval(ub)[1]**2:break
        nU,_,l,h,ml,mh=heapq.heappop(nodes)
        pivot=max(J,key=lambda i:h[i]-l[i])
        j=pivot
        mid=(l[j]+h[j])//2
        if mid==l[j]:
            heapq.heappush(nodes,(nU,next(serial),l,h,ml,mh))
            break
        ray=[x+y for x,y in zip(l,h)]
        a,c=direction(ray)
        new=bounds(B,a,0)
        if new>best:
            best=new; best_ray=ray
            target=dc_interval(best)[0]**2*10**6
            f0=max(f0,bounds(b,a,m)[0])
            v,w=a,c
            fw=bounds(b,w,m)[1]
        # The incumbent may be outside this box. The upper enclosure of
        # its normalized direction still provides a valid comparison.
        z=up(mh*distance2(l,h,a,c),2*D**2)
        cap=min(-nU,exp_upper(bounds(b,c,m)[1],z)) if z<D else -nU
        o=h.copy();o[j]=mid
        s=l.copy();s[j]=mid
        add(l,o,ml,mh,cap,rounds)
        add(s,h,ml,mh,cap,rounds)
        used+=1
    if not nodes:raise ArithmeticError("No surviving maximizer")
    z=dc_interval(ub)[1];y=dc_interval(original)[0]
    return {'id':row['id'],'shape':row['shape'],'level':row['level'],'M':m,'splits':used,
        'live':len(nodes),'global_upper_D':ub,'candidate_lower_D':original,'best_lower_D':best,
        'optimized_loss_max_pct':pct(y,z),'best_loss_max_pct':pct(dc_interval(best)[0],z),
        'optimized_1pct':'within' if within(y,z) else 'open',
        'improved_ray':(' '.join(map(str,best_ray)) if best>original else '')}

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('ids',nargs='+',type=int)
    parser.add_argument('--budget',type=int,default=64)
    parser.add_argument('--grid',type=int,default=49)
    parser.add_argument('--out',default='search.csv')
    opts=parser.parse_args()
    with (HERE/'inputs.csv').open() as source, (HERE/opts.out).open('w',newline='') as dest:
        rows={int(row['id']):row for row in csv.DictReader(source)}
        for i,key in enumerate(opts.ids):
            result=check(rows[key],budget=opts.budget,m=opts.grid)
            if not i:
                w=csv.DictWriter(dest,list(result));w.writeheader()
            w.writerow(result);dest.flush()
            print(key,result['splits'],result['optimized_loss_max_pct'],flush=True)
