from refine import *
rows=read('bounds_new.csv')
refine([i for i,r in enumerate(rows) if r['group']=='fresh' and float(r['dbm'])>=-12.5 and r['closed']=='0'],1801,243,'fresh_refine.csv')
