import re,zlib,numpy as np,subprocess
fn='../cl-blind/papers/1412.1830/graphics/entropy.pdf'; d=open(fn,'rb').read(); best=''
for m in re.finditer(rb'stream\r?\n(.*?)endstream',d,re.S):
    try: t=zlib.decompress(m[1]).decode('latin1')
    except Exception: continue
    if len(t)>len(best): best=t
t=best; idx=[m.start() for m in re.finditer(r'0\.368408 0\.506775 0\.709793 rg BT',t)]
for i in idx:
    j=t.find('ET',i); s=t[i:j]; tm=re.search(r'([\d.]+) 0 0 ([\d.]+) ([\d.]+) ([\d.]+) Tm',s); td=re.findall(r'([-\d.]+) ([-\d.]+) Td',s); print(i,tm.groups(),len(td)); 
    f=float(tm[1]); p=np.cumsum([(float(tm[3]),float(tm[4]))]+[(f*float(a),f*float(b)) for a,b in td],0); print(p[:2],p[-1]); 
    if len(td)>100: PL=(p,f)
    elif len(td)>5: PR=(p,f)
print(re.findall(r'\d+ \d+ m [\d. ]+ l S',t)[:0]); print([x for x in re.findall(r'0 d\s+([\d.]+ [\d.]+) m\s+([\d.]+ [\d.]+) l S',t)])
np.save('dig_L.npy',PL[0])
try: np.save('dig_R.npy',PR[0])
except Exception: pass
print(subprocess.run(['pdfinfo',fn],capture_output=True,text=True).stdout)
