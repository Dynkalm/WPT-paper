"""Interval implicit continuation between the two enclosed events. See PROOF.md."""
from rf_events import *
from branches import root
def cell(i):
    # a is the free parameter. A cell has half-width 0.0005.
    a=num(Q(555+2*i,2000));p=[a]+[num(str(t)) for t in root([float(a),.64,1.6],'curve')[1:]]
    half=D//2000
    # square in beta,x
    r=half
    assert 0<p[1].l-r<p[1].h+r<D and 15*D//10<p[2].l-r<p[2].h+r<17*D//10
    f,B=evaluate(p)
    # Uniform Taylor ranges through order 3, global fifth derivative <40000
    def g(*key):
        k=4-len(key)
        bound=0
        for n in range(1,k+1):
            coef=sum(f(*key,*j).mag() for j in itertools.product(range(3),repeat=n))
            den=fac(n)*2000**n
            bound+=(coef+den-1)//den
        den=fac(k+1)*2000**(k+1)
        bound+=(40000*D*3**(k+1)+den-1)//den
        return f(*key).ext(bound)
    A=inv([[f(i,j) for j in [1,2]] for i in [0,1]])
    box=[[g(u,j) for j in [1,2]] for u in [0,1]]
    F=[f(0),f(1)];dt=[g(0,0),g(1,0)]
    lip=max(sum((int(u==j)-inner(row,col)).mag() for j,col in enumerate(zip(*box)))for u,row in enumerate(A))
    motion=max(inner(row,F).mag()+((inner(row,dt).mag()*half+D-1)//D) for row in A)
    assert lip<D and D*motion+r*lip<D*r,(i,'contract',lip/D,motion/D)
    bb=g(1,1);assert bb.h<0
    k=g(0,1)/(-bb)
    trans=g(0,2)+k*g(1,2)
    third=g(0,0,0)+3*k*g(0,0,1)+3*k*k*g(0,1,1)+k**3*g(1,1,1)
    assert trans.l>0 and third.h<0,(i,'derivatives',float(trans),third.h/D)
    return dict(a=a.l,b=p[1].l,x=p[2].l,r=r,lip=lip,motion=motion,
        reach=(D*motion+D-lip-1)//(D-lip),Fbb_upper=bb.h,third_upper=third.h,trans_lower=trans.l)
def main():
    from concurrent.futures import ProcessPoolExecutor
    with ProcessPoolExecutor(4) as ex:cells=list(ex.map(cell,range(93)))
    for c,d in zip(cells,cells[1:]):
        assert d['a']-c['a']==D//1000
        # At the common alpha edge, the left fixed point belongs to the right cell.
        assert max(abs(c[k]-d[k])for k in ['b','x'])+c['reach']<d['r']
    r=json.loads(Path('rf_events.json').read_text())
    for key,c in [('birth',cells[0]),('exchange',cells[-1])]:
        assert all(abs(v-c[k])<c['r'] for k,ab in zip(['a','b','x'],r[key]['root']) for v in ab)
    for k in ('lip','motion','reach','Fbb_upper','third_upper','trans_lower'):
        print(k,min(c[k]for c in cells)/D,max(c[k]for c in cells)/D)
    Path('continuation.json').write_text(json.dumps(cells,indent=2))
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    main()
