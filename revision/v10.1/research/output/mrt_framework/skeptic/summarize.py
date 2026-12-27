"""Read the frozen decision ledger, count certified and unresolved cases."""
from run import *
if __name__=='__main__':
    a=read(here/'uniqueness.csv');raw=read(here/'cases.csv')
    assert len(a)==len(raw)==458
    assert 47**2*60**195*196*10**12<math.factorial(195)*(196-60)
    for r,s in zip(a,raw):
        assert r['key']==s['key']
        r['pass']=int(r['unique'])
        r['broad']=int(r['pass'] and float(r['IPR_upper'])<.2499 and float(r['C2_upper'])<.7999)
        r['sub']=int(sum(Q(s['q'+str(k)]) for k in range(16))*Q('0.027153')**2 < 1)
        if r['pass']:assert float(r['ratio_upper'])<.9999
    for tag in ('old','fresh'):
        g=[r for r in a if r['key'].startswith(tag)]
        for group in ['all','sub1V','upper','upper-sub1V']:
            h=[r for r in g if ('sub1V' not in group or r['sub']) and ('upper' not in group or r['level']in ('-5','-3','0'))]
            print(tag,group,'total',len(h),'certified',sum(r['pass']for r in h),'certified distributed',sum(r['broad']for r in h))
