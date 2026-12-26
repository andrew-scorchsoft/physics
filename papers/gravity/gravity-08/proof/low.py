import sys,csv,subprocess; sys.path.insert(0,'..'); from stars import cstar
from concurrent.futures import ThreadPoolExecutor
S=[float(r['s']) for r in csv.DictReader(open('../table.csv'))]
def one(s):
    s1=round(s-1e-6,9); c,q=cstar(s1); o=''
    for m in (2e-6,5e-6,2e-5):
        o=subprocess.run(['./central','low',repr(s1),'%.12f'%(q*(1-m))],capture_output=True,text=True).stdout.strip()
        if 'STABLE' in o: break
    return s,'%.10f'%c,o
with ThreadPoolExecutor(2) as e:
    for r in e.map(one,S): print(*r)
