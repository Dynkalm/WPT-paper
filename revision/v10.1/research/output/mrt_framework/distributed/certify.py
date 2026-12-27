"""A non-comb counterexample to uniqueness of full-support local maxima.
Run python -B certify.py with the accompanying verify.py in this directory."""
import sys
from pathlib import Path
from fractions import Fraction as Q
import json
sys.path.append(str(Path(__file__).resolve().parents[2]/'mrt_counter'/'evidence'))
from verify import D,R,J,unit,degree,trace,bracket,isqrt,rad
def assess(b100,den=100,ij=(0,1),name="edge"):
    assert __debug__
    b=[v*D//den for v in b100]
    assert len(b)==16 and all(x>0 for x in b) and sorted(J,key=lambda i:-b[i])[:2]==list(ij)
    n=degree(b)
    seeds={'MRT':unit(b),'dense':unit([D//1000+isqrt(D*D//2)*int(i in ij) for i in J])}
    result={'scale_D':D,'scale_R':R,'b_int':b100,'denominator':den,'pair':ij,'degree':2*n}
    for k,u in seeds.items():
        c=trace(b,n,u,k,False)
        x=c['u_D']
        assert min(x)>rad
        c['effective_lower_1e8']=10**8*D**4//sum((t+rad)**4 for t in x)
        c['c2_upper_1e8']=1+10**8*sum((t+rad)**2 for t in sorted(x)[-2:])//D**2
        c['min_amplitude_lower_1e8']=10**8*(min(x)-rad)//D
        c['lowerF_D']=c['F_D']-(c['F_D']+10**12-1)//10**12
        lo=bracket(c['lowerF_D'])[0]
        hi=bracket(c['upperF_D'])[1]
        c['DC_nW_lower_1e8']=10**17*(lo*27153)**2//(1600*10**12*D**2)
        c['DC_nW_upper_1e8']=1+10**17*(hi*27153)**2//(1600*10**12*D**2)
        assert c['effective_lower_1e8']>4*10**8 and c['c2_upper_1e8']<51*10**6
        result[k]=c
        print(k,{j:v for j,v in c.items() if j!='u_D'},flush=True)
    y=bracket(result['MRT']['upperF_D'])[1]
    z=bracket(result['dense']['lowerF_D'])[0]
    assert y<z
    result['gap_percent_floor_1e8']=10**10*(z*z-y*y)//(z*z)
    Path(name+'.json').write_text(json.dumps(result,indent=2),encoding='utf8')
    print('Gap floor (%)',result['gap_percent_floor_1e8']/1.e8,flush=True)
if __name__=='__main__':assess([130,130,65]+[91]*10+[65,130,130])
