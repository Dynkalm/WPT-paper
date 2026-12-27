from bounds import *
def refine(jobs,budget,m,name):
    lines=(HERE/'jobs.txt').read_text().splitlines(True)
    meta=read('thresholds.csv')
    def one(i):
        exe='bound'+str(m)+('.exe' if os.name=='nt' else '')
        p=subprocess.run([str(HERE/exe),str(budget)],input=lines[i],capture_output=True,text=True,check=True)
        r=list(csv.DictReader(io.StringIO(p.stdout)))[0]
        return {**meta[i],**r,'M':m}
    with ThreadPoolExecutor(4) as pool,(HERE/name).open('w',newline='') as f:
        for j,r in enumerate(pool.map(one,jobs)):
            if j==0:w=csv.DictWriter(f,r.keys());w.writeheader()
            w.writerow(r);f.flush()
            print(r['key'],r['shape'],r['nodes'],r['closed'],flush=True)
if __name__=='__main__':
    rows=read('bounds_new.csv')
    jobs=[i for i,r in enumerate(rows) if r['group']!='fresh' and r['closed']=='0']
    refine(sorted(jobs,reverse=True),60001,97,'refine.csv')
