"""Run without arguments to check the frozen interval ledger. Add --full for a fresh replay."""
from band import *
from collections import Counter
from tempfile import TemporaryFile
from fractions import Fraction as Q
V=Q('0.027153')
def compile_data(r,cells,shapes):
    lines=[]
    for name in shapes:
        a=[Q(shapes[name]['r2_'+str(i)]) for i in range(16)]
        assert min(a)>0 and max(a)==1
        b=[math.isqrt(v.numerator*144*(1<<84)//v.denominator) for v in a]
        for point,v in zip(b,a):
            assert point**2<=144*(1<<84)*v<(point+1)**2
        extra=' '.join(map(str,b+[z+1 for z in b]))
        upper=Q(12);seq=[row for row in cells if row['name']==name]
        assert seq and len(seq)==int(r[name]['cells'])
        for z in seq:
            lo,hi=Q(z['lo']),Q(z['hi'])
            assert hi==upper and 1<=lo<hi and 64%lo.denominator==0
            upper=lo
            assert 1<=int(z['it'])<=24 and 0<=float(z['ratio'])<1
            lines.append(' '.join([name,z['lo'],z['hi'],extra]));extra=''
        assert upper==Q(r[name]['lower'])
        assert float(r[name]['max_bound'])==max(float(z['ratio'])for z in seq)
        # Compare decimal display fields with exact nominal powers and shape.
        assert abs(float(r[name]['S_lower'])/math.sqrt(float(sum(a)*upper**2))-1)<1e-12
        assert abs(float(r[name]['peak_at_start'])/math.sqrt(float(V**2*sum(a)*upper**2))-1)<1e-12
        power=10*V**2*upper**2 # mW at RF ceiling
        assert abs(10*math.log10(float(power))-float(r[name]['ceiling_dbm']))<1e-10
        if shapes[name]['group']=='simulated':assert 10**6*power**10<1
        if shapes[name]['group']=='archived':assert 10**5*power**10<1
        assert 10**3*power**10<1
        assert V**2*sum(a)*upper**2<1
    return lines
def run_group(prefix,shapes):
    r={z['name']:z for z in read(prefix+'summary.csv')}
    cells=read(prefix+'cells.csv')
    assert len(r)==len(shapes)==68
    lines=compile_data(r,cells,shapes)
    assert len(lines)==len(cells)
    print(prefix+'cells.csv',len(lines),'cells for',len(r),'shapes')
    print('max curvature ratio',max(float(z['ratio'])for z in cells))
    for group in ('simulated','archived','constructed'):
        names=[name for name in r if r[name]['group']==group]
        assert len(names)==dict(simulated=48,archived=14,constructed=6)[group]
        worst=max(names,key=lambda name:float(r[name]['lower']))
        print(group,len(names),worst,r[worst]['lower'],r[worst]['ceiling_dbm'])
    if '--full' in sys.argv:
        suffix='.exe'if os.name=='nt'else''
        exe=root/(('full_uniform'if prefix else'full')+suffix)
        with TemporaryFile(mode='w+t') as f:
            f.write('\n'.join(lines)+'\n');f.seek(0)
            p=subprocess.run([str(exe)],stdin=f,stdout=subprocess.PIPE,text=True,check=True,timeout=900)
        upper=0
        for line,z in zip(p.stdout.splitlines(),cells,strict=True):
            n,s,t,k,ub,ipr,amp=line.split(',')
            assert z['name']==n and float(s)==float(z['lo'])and float(t)==float(z['hi'])
            assert 1<=int(k)<=24 and 0<=float(ub)<1
            upper=max(upper,float(ub))
        print('Verified every interval using the full degree-196 evaluator. Max ratio',upper,flush=True)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions must be enabled')
    limits=[15,20,25,30,34,39,43,47,52,56,60,64,68,73,77,81,85,89,93,97]
    for h,k in list(zip(range(3,61,3),limits))+[(60,98)]:
        assert 2*k>h and 49**2*h**(2*k-1)*2*k*10**12<math.factorial(2*k-1)*(2*k-h)
    assert Q.from_float(.69314718055994)<sum(Q(2,(2*n+1)*3**(2*n+1))for n in range(20))
    assert 10*V**2*12**2>1 and 10*V**2<Q(1,100)
    shapes={z['name']:z for z in read('shapes.csv')}
    assert all(Q(shapes['Triplet']['r2_'+str(i)])==(1 if i==1 else Q(3,4) if i in(7,13)else Q(4,625))for i in range(16))
    for prefix in ('','uniform_'):run_group(prefix,shapes)
    def safe0(z):return sum(Q(z['r2_'+str(i)])for i in range(16))<10
    print('Below 1 V even at 0 dBm',Counter(z['group']for z in shapes.values()if safe0(z)))
    print('PASS')
