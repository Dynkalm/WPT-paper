"""MRT, singleton and all 15 strongest-anchored equal dense pairs versus one other pair."""
from verify import D,R,J,degree,trace,bracket,unit,isqrt,Path,json,jet
from concurrent.futures import ProcessPoolExecutor
B=[42279,12195,14524,14330,13395,14503,6464,25495,26045,9226,17473,13343,12801,9095,17009,26654]
b=[a*(D//10000) for a in B]
def run(pair):
    v=b if pair=='MRT' else [D//1000+isqrt(D**2//2)*int(j in pair) for j in J]
    return trace(b,degree(b),unit(v),str(pair),False)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Keep assertions enabled')
    todo=['MRT']+[(0,i) for i in range(1,16)]+[(1,3)]
    out={}
    with ProcessPoolExecutor(4) as ex:
        for t,r in zip(todo,ex.map(run,todo)):
            out[str(t)]=r
            print(t,r['steps'],r['L_R']/R,flush=True)
    f=out[str(todo[-1])]['F_D']
    lower=f-(f+10**12-1)//10**12
    tone=jet(b,[D]+[0]*15,degree(b))[0]+D//10**25
    upper=max([tone]+[out[str(t)]['upperF_D'] for t in todo[:-1]])
    y=bracket(upper)[1];z=bracket(lower)[0]
    assert y<z
    pct=10**10*(z*z-y*y)//(z*z)
    print('floor percent',pct/1e8)
    Path('anchor.json').write_text(json.dumps(dict(b_1e4=B,tone_upper_D=tone,upper_D=upper,lower_D=lower,loss_pct_1e8=pct,orbits=out),indent=2))
