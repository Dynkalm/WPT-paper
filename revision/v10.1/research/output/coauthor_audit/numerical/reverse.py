"""Check that the ordering of the two starts reverses with transmit power only."""
from verify import D,R,J,degree,trace,bracket,unit,rad,isqrt,Path,json
from certify import power
def run():
    if not __debug__:raise RuntimeError('Assertions required')
    b=[(21000 if j%5==0 else 11403)*(D//10000) for j in J]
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
    y=out['MRT']['y_lo'];z=out['pair']['y_hi']
    assert y>z
    out['pair_loss_floor_pct_1e8']=10**10*(y*y-z*z)//(y*y)
    print(out['pair_loss_floor_pct_1e8']/1e8)
    Path('reverse.json').write_text(json.dumps(out,indent=2))
if __name__=='__main__':run()
