"""Replay exact uniqueness checks from nominal b_i². Run after compiling unique.cpp."""
import csv,math,sys,io,subprocess,os
from fractions import Fraction as Q
from pathlib import Path
here=Path(__file__).resolve().parent
N=16
def read(p):
    with p.open() as f:return list(csv.DictReader(f))
def write(p,rows):
    with p.open('w',newline='') as f:
        w=csv.DictWriter(f,rows[0].keys());w.writeheader();w.writerows(rows)
def prepare():
    base=here/'../../mrt_recovery'
    rows=[]
    for i,r in enumerate(read(base/'prior/inputs.csv')):
        x=[Q(r['PT'])*(10*Q(r['h'+str(j+1)])/Q('0.027153'))**2 for j in range(N)]
        rows.append(row('old'+r['id'],r['shape'],r['level'] if r['mode']=='controlled' else 'fixed',x))
    for i,r in enumerate(read(base/'assessment.csv')[:384]):
        x=[Q(r['b'+str(j+1)])**2 for j in range(N)]
        rows.append(row('fresh'+str(i),r['shape'],r['dbm'],x))
    write(here/'cases.csv',rows)
def row(key,name,level,x):
    return dict(key=key,name=name,level=level,**{'q'+str(j):str(x[j]) for j in range(N)})
def dyadic(x):
    return math.isqrt(x.numerator*2**84//x.denominator)
def run():
    rows=read(here/'cases.csv')
    def encode(r):
        a=[dyadic(Q(r['q'+str(j)])) for j in range(N)]
        return ' '.join([r['key'],*map(str,a),*map(str,[z+1 for z in a])])+'\n'
    s=''.join(map(encode,rows))
    t=subprocess.run([str(here/('unique.exe' if os.name=='nt' else 'unique'))],input=s,capture_output=True,text=True)
    if t.returncode:print(t.stderr,t.stdout[-300:]);raise RuntimeError(t.returncode)
    res=list(csv.DictReader(io.StringIO(t.stdout)))
    output=[]
    for a,b in zip(rows,res,strict=True):
        assert a['key']==b['key']
        output.append(dict(name=a['name'],level=a['level'],**b))
    write(here/'uniqueness.csv',output)
    for group in ('old','fresh'):
        selected=[r for r in output if r['key'].startswith(group)]
        for level in list(dict.fromkeys(r['level'] for r in selected))+['all']:
            rr=[r for r in selected if level in (r['level'],'all')]
            ok=[r for r in rr if r['unique']=='1']
            broad=[r for r in ok if float(r['IPR_upper'])<1/3 and float(r['C2_upper'])<.8]
            print(group,level,len(rr),len(ok),len(broad),sum(float(r['IPR_upper'])<.25 for r in ok))
if __name__=='__main__':
    if 'prepare' in sys.argv:prepare()
    run()
