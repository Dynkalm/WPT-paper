"""One-link checks for the 16-tone model. No historical outputs are used.
The point checker supports -20 to 0 dBm on a 0.1 dB grid. Use linear magnitudes.
Example: python -B check_link.py --link 15 --dbm -11 --steps 16
"""
from fractions import Fraction as Q
from pathlib import Path
import argparse, sys, csv, math
here=Path(__file__).resolve().parent
sys.path[:0]=[str(here/n)for n in ('leader','certificate','bounds')]
import band, points, verify as v, screen as weak
def assess(h,p,k,eps):
    if not __debug__:raise ValueError("Keep Python assertions enabled.")
    if not (-20<=p<=0 and (10*p).denominator==1 and 0<eps<50 and 0<=k<=20):
        raise ValueError("Use a ceiling from -20 to 0 dBm in 0.1 dB steps, 0 to 20 updates and a loss percent strictly between 0 and 50.")
    if len(h)!=16 or min(h)<=0:raise ValueError("16 positive ordered magnitudes required")
    q=[(t/max(h))**2 for t in h]
    i=q.index(1)
    print('Maximum attainable RF input',float(p),'dBm. Tolerance',float(eps),'percent of optimal DC.')
    print('Upper limit on aligned peak (V, approximate)',round(.027153*math.sqrt(float(band.x2bounds(p)[1]*sum(q))),6))
    if weak.Screen(h).ok(weak.drive(int(10*p)),True):
        print('GLOBAL. Transmit tone',i,'directly. Unique local and global maximum under the model.')
        return
    print('Global single-tone test undecided.')
    danger=points.point('custom',q,float(p))
    if danger and Q(str(danger['floor_pct']))>eps:
        print('TRACKING RISK. Exact ascent from a unit waveform with up to',danger['off_power_pct'],
        'percent of power outside tone',i,'converges to that tone. DC loss is at least',danger['floor_pct'],'percent.')
        print('A feasible rival is MRT with the leader amplitude multiplied by',danger['w'],'before normalization.')
    else:print('No material tracking loss proved by the two trial waveforms.')
    tl,th=band.x2bounds(p)
    if th*sum(q)>=64:
        print('MRT trajectory unresolved. This integer checker requires drive norm below 8.')
        return
    assert 2*v.N<197 and v.D*64*8**(2*v.N-1)*(2*v.N)<math.factorial(2*v.N-1)*(2*v.N-8)
    b=v.b_bounds(h,p);u=v.norm_bounds(*b)
    for _ in range(k):
        u=v.norm_bounds(v.jet(b[0],u[0],False,False)[1],v.jet(b[1],u[1],True,False)[1])
    lower=v.jet(b[0],u[0],False,True);upper=v.jet(b[1],u[1],True,True)
    print('After',k,'MRT-started updates, DC is at least',v.floor6(v.nw(v.voltage(lower[0])[0])),'nW.')
    try:cap=v.wall(b,u,lower,upper,None)
    except (AssertionError,ArithmeticError,OverflowError,ValueError):
        print('No verified neighborhood. MRT trajectory unresolved.');return
    if not cap['upper'] or cap['upper']>3000*v.D:
        print('No useful upper bound on the continuation. MRT trajectory unresolved.');return
    rival=[]
    for inds in [[i],sorted(range(16),key=lambda j:-h[j])[:2]]:
        direction=v.direction([int(j in inds)for j in range(16)])
        f=v.jet(b[0],direction[0],False,False)[0]
        rival.append((v.voltage(f)[0],inds))
    lo,inds=max(rival)
    hi=v.voltage(cap['upper'])[1]
    loss=100*(1-(hi/lo)**2)
    print('Upper bound on continuing this exact search',v.ceil6(v.nw(hi)),'nW.')
    print('Equal power on offsets',inds,'gives at least',v.floor6(v.nw(lo)),'nW.')
    if loss>eps:
        print('PROVED LOSS. This MRT-started run loses at least',v.floor6(loss),'percent relative to the global optimum. Change waveform.')
    else:print('No material loss established. Global optimality remains unresolved.')
if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    g=a.add_mutually_exclusive_group(required=True)
    g.add_argument('--link',type=int,choices=range(96),metavar='0..95')
    g.add_argument('--gains',nargs=16,type=Q)
    a.add_argument('--dbm',type=Q,required=True)
    a.add_argument('--steps',type=int,default=16)
    a.add_argument('--percent',type=Q,default=Q(1))
    c=a.parse_args()
    if c.link is not None:
        row=band.rows(here/'certificate/stress_links.csv')[c.link]
        assert int(row['link'])==c.link
        c.gains=[Q(row['h'+str(j)])for j in range(1,17)]
    assess(c.gains,c.dbm,c.steps,c.percent)
