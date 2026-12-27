"""Write channel drive rows for the optional C++ timing test."""
from screen import *
base=Path(__file__).resolve().parent
source=Path(sys.argv[1]) if len(sys.argv)>1 else base.parents[1]
for group in ['stress','fresh']:
    if group=='stress':
        b=[]
        for r in read(source/'mrt_recovery/stress_links.csv'):
            h=vector(r,'h')
            for l in range(-200,-99):b.append(h/h.max()*10*(10**((l/10-30)/20))/V)
    else:
        b=[vector(r,'b')for r in read(source/'mrt_recovery/assessment.csv')if r['group']=='fresh']
    np.savetxt(base/(group+'_drives.csv'),np.stack(b),fmt='%.17g')
