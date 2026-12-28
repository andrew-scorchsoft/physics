import re,zlib,numpy as np
d=open('../cl-blind/papers/1412.1830/graphics/entropy.pdf','rb').read()
for m in re.finditer(rb'stream\r?\n(.*?)endstream',d,re.S):
    try: t=zlib.decompress(m[1])
    except Exception: continue
    if len(t)>30000: break
t=t.decode('latin1'); i=t.find('0.368408 0.506775 0.709793 rg BT'); j=t.find('ET',i); td=[tuple(map(float,x)) for x in re.findall(r'([-\d.]+) ([-\d.]+) Td',t[i:j])]
p=np.cumsum([(31.032662,46.240791)]+[(20*a,20*b) for a,b in td],0); x=1+(p[:,0]-p[0,0])/446.; S=(p[:,1]-p[0,1])/89.2   # first blue point taken as (1,0): offset of the marker glyph unknown (<0.003 in S)
print(len(x),x[-1],S[-1]); np.savez('S_n8.npz',x=x,S=S)
as_=6.989; r=np.sqrt(S/np.pi); f=lambda rr:np.interp(rr,r,x)*as_
print('r_+ at a=7.22,7.36,8.06,9,10,12:',[round(float(np.interp(a/as_,x,r)),3) for a in (7.22,7.36,8.06,9,10,12)])
rs=np.linspace(.01,3,30000); L2=rs**2/(1+6*rs**2); E=(1+3*rs**2)/(1+6*rs**2)
for De in (2,4,5,6,7,8,10):
  for rq in (.95,1,1.05,1.1,1.15,1.2):
    if De not in(8,) and rq!=1: continue
    m2=De*(De-3); q2=(De*rq)**2; me=(m2-q2*E); un=rs[me*L2<-.25]; neg=rs[me<0]; hi=un.max(); hn=neg.max()
    print('De %g q/qW %g: BF-unstable r_+ %.4f..%.4f -> a %.3f..%s ; m_eff^2<0 up to r_+ %.4f -> a %s'%(De,rq,un.min(),hi,f(un.min()),'%.3f'%f(hi) if hi<r[-1] else ('>%.2f'%(x[-1]*as_)),hn,'%.3f'%f(hn) if hn<r[-1] else '>%.2f'%(x[-1]*as_)))
