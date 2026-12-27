from pathlib import Path
import subprocess,sys,csv,math
from fractions import Fraction as Q
origin=Path("output/coauthor_audit/theory/phase_map/peak").resolve()
out=Path("output/revision_work/math_check").resolve()
out.mkdir(parents=True,exist_ok=True)
src=(origin/'band.cpp').read_text()
src=src.replace('double ratio(const','V bestvector;\ndouble ratio(const').replace('  best=min(best,up(top/mu));','  if(up(top/mu)<best)bestvector=v;\n  best=min(best,up(top/mu));').replace('       return t;',r'''       cerr<<setprecision(17)<<name<<','<<x0<<','<<x1<<','<<t<<','<<ub<<','<<m<<','<<margin;
       for (auto vals:{l,h,bestvector})for(auto x:vals)cerr<<','<<x;cerr<<endl;
       return t;''')
(out/'witness.cpp').write_text(src)
subprocess.run(['g++','-std=c++17','-static','-O2','-ffp-contract=off','-fno-fast-math','-DFULL','-DUNIFORM','witness.cpp','-o','witness.exe'],cwd=out,check=True)
def read(f):return list(csv.DictReader((origin/f).open()))
CS=read('uniform_cells.csv')
gains=read('shapes.csv')
lines=[]
for row in gains:
    name=row['name']
    a=[Q(row[f'r2_{i}']) for i in range(16)]
    assert max(a)==1 and min(a)>0
    b=[math.isqrt(v.numerator*144*(1<<84)//v.denominator) for v in a]
    extra=' '.join(map(str,b+[z+1 for z in b]))
    upper=Q(12)
    for z in (t for t in CS if t['name']==name):
        assert Q(z['hi'])==upper and Q(z['lo'])<upper
        upper=Q(z['lo'])
        lines.append(' '.join([name,z['lo'],z['hi'],extra]));extra=''
assert len(lines)==608
with (out/'joint_witness.csv').open('w') as log:
    log.write(','.join(['profile','xlo','xhi','steps','ratio','scaled_mult_lower','log_margin']+[f'{p}_{j}' for p in ['l','z','v'] for j in range(16)])+'\n')
    log.flush()
    result=subprocess.run([str(out/'witness.exe')],cwd=out,input='\n'.join(lines)+'\n',stderr=log,stdout=subprocess.PIPE,check=True,text=True)
data=list(csv.DictReader((out/'joint_witness.csv').open()))
assert len(data)==608
for z,d in zip(CS,data,strict=True):
    assert z['name']==d['profile'] and Q(z['lo'])==Q(d['xlo']) and Q(z['hi'])==Q(d['xhi'])
    assert float(d['ratio'])<1 and int(d['steps'])<=24
print('total',len(data),'maxratio',max(float(t['ratio']) for t in data))
print([a for a in data if a['profile']=='flat' and a['xlo']=='6'])

