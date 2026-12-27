"""Callable recovery rule. DC values are model predictions. No global flag is inferred."""
from recovery import *
def choose(magnitudes,ceiling_dbm,full=False):
    """Pass 16 positive magnitudes in increasing frequency order and a ceiling in dBm.
    Returns a feasible unit allocation, every score and the selected diagnostic.
    Scoring uses the 2048 point envelope. Exact proofs are separate."""
    h=np.array(magnitudes,float)
    if h.shape!=(16,) or not np.isfinite(h).all() or min(h)<=0:raise ValueError('16 positive gains required')
    if not -20<=ceiling_dbm<=0:raise ValueError('expected a ceiling from -20 to 0 dBm')
    b=level(h,ceiling_dbm)
    u,r=solve(b,b,grid=256)
    w,_=two(b)
    z=pair(b) if np.count_nonzero(w)==1 else w
    a,s=solve(b,z,grid=256,cap=8)
    cand={'MRT':u,'tone':I[b.argmax()],'split':w,'short':a}
    steps={'MRT':int(r[3]),'short':int(s[3])}
    if full:
        v,c=solve(b,pair(b)+.001,grid=256)
        cand['restart']=v;steps['restart']=int(c[3])
    scores={k:diagnostics(b,x) for k,x in cand.items()}
    pick=max(scores,key=lambda k:scores[k]['L'])
    return dict(u=cand[pick].copy(),choice=pick,scores=scores,steps=steps,
                certified=False,ceiling_dbm=ceiling_dbm)
if __name__=='__main__':
    s=sys.argv[1] if len(sys.argv)>1 else 'A12'
    x=float(sys.argv[2]) if len(sys.argv)>2 else centers[s]
    result=choose(shapes[s],x,'--full' in sys.argv)
    print(s,x,'dBm. Each value is predicted nW, peak V, normalized residual.')
    for k,r in result['scores'].items():print(k,r['dc_nW'],r['peak_V'],r['resid'])
    print(result['choice'],result['u'],'Global gap unverified.')
