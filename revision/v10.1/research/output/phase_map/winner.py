"""Prove that the upper trajectory at x=1.700 reaches the unique global optimum."""
import exchange_bound as eb
from rf_events import num,trig,evaluate,I,D,Q,Path,json
from math import acos,atan,tan
def run():
    r=json.loads(Path('dynamics/starts.json').read_text())
    s=r['drives']['1.700']['MRT']
    u=[Q(y,r['D']) for y in s['u_D']]
    # Float angles only propose a reference. Verify it independently below.
    a=num(str(acos(float(u[1]))));b=num(str(atan(float(u[13]/u[7]))))
    x=num('1.7');S=trig(a,1)
    assert 0<a.l<a.h+1<D and 0<b.l<b.h+1<D and S.l>49*D//100
    ref=[num(0)]*16
    ref[1]=trig(a,0);ref[7]=S*trig(b,0);ref[13]=S*trig(b,1)
    assert sum((ref[i]-u[i]).mag()**2 for i in range(16))<D**2//10**24
    # Projection into the triple holds for this limiting local maximum by tail exclusion.
    # The reference and limit are within 2e-12 in norm, hence 1e-10 per angle.
    H=trig(a/2,1)/trig(a/2,0);L=trig(b/2,1)/trig(b/2,0)
    eb.X=Q(17,10);eb.H=Q(H.l,D);eb.L=Q(L.l,D)
    assert H.h-H.l<D//10**14 and L.h-L.l<D//10**14
    f,B=evaluate([a,b,x])
    # angle changes <=2.01e-5 per coordinate. row perturbation <=.097
    assert max(f(0,0).h,f(1,1).h)+f(0,1).mag()+D//10<0
    delta=Q(s['lowerF_D'],r['D'])-Q(B[0].h,D)
    assert delta>0
    eb.check(delta,Q(1,10**5),'winner.json')
    print('PASS. All other global candidates excluded at x=1.700.')
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Keep assertions enabled')
    run()
