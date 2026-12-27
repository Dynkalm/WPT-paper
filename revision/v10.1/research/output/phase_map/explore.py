"""Build a self-contained visual guide to the frozen study. No remote resources."""
import csv,json,math
from fractions import Fraction as Q
from pathlib import Path
def rows(p):
    with open(p)as f:return {r['name']:r for r in csv.DictReader(f)}
def get(p):return json.loads(Path(p).read_text())
def rf(x):return 10*math.log10(10*(.027153*x)**2)
shapes=rows('peak/shapes.csv')
channels=rows('channel_map.csv')
jump=rows('resonance.csv')
events=get('rf_events.json')
def event(name):
    a,b=events[name]['root'][-1] if name!='escape' else events['escape']
    return rf((a+b)/(2*events['scale']))
out={}
for k,r in channels.items():
    def num(field):
        return float(r[field]) if r[field] else None
    low=num('dBm_series')
    rivals=[t for t in (num('dBm_rival'),float(jump[k]['rival_dbm']or 0) if jump[k]['rival_x'] else None, num('dBm_unstable')) if t is not None]
    rival=min(rivals,default=None)
    if k=='Triplet':low=rival=event('exchange')
    out[k]=dict(group=r['group'],low=low,rival=rival,stable=num('dBm_stable'),unstable=num('dBm_unstable'),
        joint=num('dBm_joint'),peak=num('dbm_1V'),R=num('R'),leader=r['leader'],test=jump[k]['status'],
        gains=[math.sqrt(float(Q(shapes[k]['r2_'+str(i)]))) for i in range(16)])
assert len(out)==68
s=Path('explore.template').read_text(encoding='utf-8')
Path('WPT_explorer.html').write_text(s.replace('__SHAPES__',json.dumps(out,ensure_ascii=False,separators=(',',':'))).replace('__BIRTH__',repr(event('birth'))),encoding='utf-8')
