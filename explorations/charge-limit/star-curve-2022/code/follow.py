import subprocess,sys,os
from mpmath import mp,mpf,log,exp,nstr
mp.dps=36
exe,e,tol,K,s0,A0,s1,A1,ds,smax=sys.argv[1:11]; smax=mpf(smax)
pts=[(mpf(s0),mpf(A0)),(mpf(s1),mpf(A1))]; ds=mpf(ds); out=sys.argv[11]
def one(s,A):
    t=subprocess.run([exe,e,tol,K,'one',nstr(s,34),nstr(A,34)],capture_output=True,text=True).stdout.split()
    d={t[i]:t[i+1] for i in range(1,len(t)-1,2)}; return d
side=lambda d: 1 if float(d['F'])>0 and d['nodes']=='0' else -1
f=open(out,'w'); fails=0
while (pts[-1][0]<smax if ds>0 else pts[-1][0]>smax):
    (a,la),(b,lb)=[(p,log(q)) for p,q in pts[-2:]]
    if len(pts)>2:
        c,lc=pts[-3][0],log(pts[-3][1]); s=b+ds
        pl=la*(s-b)*(s-c)/((a-b)*(a-c))+lb*(s-a)*(s-c)/((b-a)*(b-c))+lc*(s-a)*(s-b)/((c-a)*(c-b))
    else: s=b+ds; pl=lb+(lb-la)/(b-a)*ds
    w=mpf(os.environ.get('W0','1e-6'))if len(pts)>4 else mpf('1e-5'); ok=False
    while w<float(os.environ.get('WM','0.02')):
        A,B=exp(pl-w),exp(pl+w); sA,sB=side(one(s,A)),side(one(s,B))
        if sA!=sB: ok=True;break
        w*=3
    if not ok:
        ds/=2; fails+=1
        if fails>12: print('stop',nstr(s,10)); break
        continue
    eps=mpf('1e-18') if 'ld' in exe else mpf('1e-32')
    while (B-A)>eps*A:
        m=(A+B)/2
        if side(one(s,m))==sA: A=m
        else: B=m
        if m==A and m==B: break
    d=one(s,A); 
    if d['st']!='0': d=one(s,B)
    if d['st']!='0':
        ds/=2; fails+=1
        if fails>int(os.environ.get('MAXF',12)): print('stop',nstr(s,12)); break
        continue
    pts.append((s,(A+B)/2))
    f.write(' '.join('%s %s'%kv for kv in d.items())+'\n');f.flush()
    print(d['s0'][:9],d['A0'][:12],'st',d['st'],'Om',d['Om'][:10],'M',d['M'][:9],'QN',d['QN'][:9],'psip',d['psip'][:7],'Nmin',d['Nmin'][:12],d['Nmin'][-4:],'rmin',d['rmin'][:10],'sig0',d['sig0'][:9],d['sig0'][-4:],flush=True)
