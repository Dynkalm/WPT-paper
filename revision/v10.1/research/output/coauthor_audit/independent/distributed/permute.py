"""Move the gain at 10 to 11. Verify that both starts then converge to the same limit."""
from verify import D,R,J,degree,trace,bracket,unit,rad,isqrt,Path,json
from certify import power
def run():
    if not __debug__:raise RuntimeError('Assertions required')
    b=[(2000 if j in (0,5,11,15) else 1086)*(D//1000) for j in J]
    assert sum(x*x for x in b)<36*D**2
    z=[D//1000+isqrt(D**2//2)*int(j in (0,5)) for j in J]
    out={}
    for name,v in [('MRT',b),('pair',z)]:
        a=trace(b,degree(b),unit(v),name,False)
        low=a['F_D']-(a['F_D']+10**12-1)//10**12
        a.update(y_lo=bracket(low)[0],y_hi=bracket(a['upperF_D'])[1])
        a['nW_low_1e8']=int(10**8*power(a['y_lo']))
        a['nW_high_1e8']=int(10**8*power(a['y_hi']))+1
        hi=[t+rad for t in a['u_D']]
        assert 3*sum(t**4 for t in hi)<D**4 and 5*sum(t*t for t in sorted(hi)[-2:])<4*D**2
        print(name,a['steps'],a['L_R']/R,a['nW_low_1e8']/1e8,flush=True)
        out[name]=a
    # Intersecting invariant balls. The midpoint is in both and its orbit has one limit.
    dist=sum((x-y)**2 for x,y in zip(out['MRT']['u_D'],out['pair']['u_D']))
    print('separation / radius',isqrt(dist)/rad)
    assert dist<4*rad**2
    Path('permuted.json').write_text(json.dumps(out,indent=2))
if __name__=='__main__':run()
