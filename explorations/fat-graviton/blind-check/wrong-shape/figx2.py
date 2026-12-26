import re,json,sys,numpy as np
exec(open('figx.py').read().split("# y ticks")[0])
sy=lambda y:(y-629.84375)/1138.79
T={'rgb(0%, 0%, 100%)':[], 'rgb(0%, 50%, 0%)':[], 'rgb(100%, 0%, 0%)':[]};C={}
for a,d,b in ps:
    st=re.search(r'stroke="([^"]*)"',a)
    if not st or st[1] not in T: continue
    n=[float(v) for v in re.findall(r'-?\d+\.?\d*',d)]; x=np.array(n[0::2]);y=np.array(n[1::2])
    if len(x)==2 and x[0]==x[1]: T[st[1]].append((sx(x[0]),sy(y.mean()),abs(sy(y[1])-sy(y[0]))/2))
    if len(x) in(40,41): C[st[1]]=np.c_[sx(x),sy(y)]
A=[np.array(sorted(v)) for v in T.values()]
json.dump(dict(pts=[a.tolist() for a in A],curve=[c.tolist() for c in C.values()]),open('fig5a.json','w'))
s=np.array([r[1] for r in runs])
for (a,b,c),(p,q,e),(u,v,w) in zip(*A):
    # nearest table match by torques
    k=min(runs,key=lambda r:((r[3]-b)/.01)**2+((r[5]-q)/.01)**2+((r[7]-v)/.01)**2)
    d=((k[3]-b)**2+(k[5]-q)**2+(k[7]-v)**2)**.5
    print(f"{a:8.2f} {b:.4f} {c:.4f} {q:.4f} {e:.4f} {v:.4f} {w:.4f}|", k[0],k[1],round(a-k[1],2) if d<.004 else '')
for c in C.values(): print(np.round(c[:41],4).tolist()[:45])
