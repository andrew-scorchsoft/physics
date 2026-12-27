from thermo import *; H='../cl-heavy/'; out={}
for f in glob.glob(H+'*.pkl'):
    if 'bare' in f or '/dl' in f: continue
    try: d=pickle.load(open(f,'rb'))
    except Exception: continue
    if not isinstance(d,dict) or abs(d.get('De',0)-8)>1e-9 or abs(d.get('q',0)-8)>1e-9: continue
    a,p=pr_smooth(f); g=G2(d['nt'],d['y'],8.,8.,d['al']); A=g.ax(d['U']); out[f.split('/')[-1]]=(a,p,A[:,6].max())
for k,v in sorted(out.items(),key=lambda t:t[1][2]): print(k,'a %.5f prho %.5f Phi %.4f'%v)
