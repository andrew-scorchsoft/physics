"""Scout D, Q0506: why do two analyses of the quasar alpha data give ~4 and ~2.3 sigma?
Usage: python D-alpha-dipole.py king.tsv
king.tsv: curl "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/MNRAS/422/3370&-out.max=1000&-out.all" (King et al. 2012). Below in ppm.
Dedicated sample: Table II of 1701.08724 (20 values), typed from its LaTeX source.
Remeasured sample: Table 3 of 1510.02536 (best fits), typed from its LaTeX source.
Sky positions of the dedicated sample are rounded to the name (<1 deg), which is ample."""
import sys, numpy as np
from scipy.stats import chi2, norm
D2R=np.pi/180
def vec(ra,de): ra,de=np.asarray(ra)*D2R,np.asarray(de)*D2R; return np.c_[np.cos(de)*np.cos(ra),np.cos(de)*np.sin(ra),np.sin(de)]
def J(n):  # Jhhmmss+ddmmss
    s=1 if '+' in n else -1; a,b=n[1:].replace('-','+').split('+')
    return 15*(int(a[:2])+int(a[2:4])/60),s*(int(b[:2])+int(b[2:4])/60)
rows=[l.rstrip('\n').split('\t') for l in open(sys.argv[1]) if l[0] in '0123' and l.count('\t')>10]
K=dict(ra=[],de=[],z=[],y=[],e=[],vlt=[],flag=[],out=[],name=[])
for r in rows:
    for k,v in zip(K,(float(r[0]),float(r[1]),float(r[6]),10*float(r[7]),10*float(r[8]),r[9].strip()=='VLT',int(r[10]),int(r[11]),r[4].strip())): K[k].append(v)
K={k:np.array(v) for k,v in K.items()}; good=K['out']==0
print('rows',len(rows),'kept',good.sum(),'VLT',(good&K['vlt']).sum(),'flags',{f:int((good&(K['flag']==f)).sum()) for f in (1,2,3)})
ded=[('J0026-2857',3.5,8.9),('J0058+0041',-1.4,7.2),('J1551+1911',-7.5,5.5),('J0517-4410',-1.4,.9),('J1237+0106',-4.5,8.7),
('J1551+1911',-.7,6.6),('J0841+0312',3.,4.),('J0841+0312',5.7,4.7),('J0108-0037',-8.4,7.3),('J0003-2323',-1.5,2.6),('J1029+1039',-1.7,10.1),
('J1106-1821',-4.7,5.3),('J2220-2803',1.3,2.6),('J1944+7705',-7.9,6.2),('J1551+1911',-6.4,7.2),('J1103-2645',3.5,2.5),('J2208-1944',-4.6,6.4),
('J1755+5748',4.7,4.7),('J0103+1316',-.7,6.8),('J0103+1316',-.2,12.9)]
w15=[('J1344-1035',.873,29.9,17.7),('J1344-1035',1.278,3.37,11.3),('J1344-1035',1.915,4.59,9.68),('J0124-3744',.822,9.23,10.9),('J0124-3744',.859,21.6,20.7),
('J0124-3744',1.243,4.07,8.81),('J0240-2309',1.635,6.08,12.3),('J0240-2309',1.637,-2.37,11.8),('J0240-2309',1.657,-9.58,13.),('J0003-2323',.452,-7.06,7.13),
('J0111-3503',1.182,2.98,9.65),('J0111-3503',1.35,1.75,3.78),('J2220-2803',.942,6.86,11.3),('J2220-2803',1.556,10.5,5.2),('J1350-2512',1.439,-.71,4.04),
('J0455-4216',.908,-12.4,5.4),('J0455-4216',1.858,.69,34.),('J0004-4157',1.542,-11.5,12.9),('J0004-4157',2.168,16.4,13.5),('J0004-4157',2.302,16.,8.52)]
def fit(X,y,e,mono,label,boot=20000,seed=1):
    M=np.c_[X,np.ones(len(y))] if mono else X
    W=M/e[:,None]; C=np.linalg.inv(W.T@W); p=C@(W.T@(y/e)); c1=np.sum(((y-M@p)/e)**2)
    m0=np.sum(y/e**2)/np.sum(1/e**2) if mono else 0.; c0=np.sum(((y-m0)/e)**2)
    A=np.linalg.norm(p[:3]); u=p[:3]/A; sA=np.sqrt(u@C[:3,:3]@u); d=c0-c1
    # King-style bootstrap: shuffle normalised values over positions -> how often is amplitude chi2 as big
    rng=np.random.default_rng(seed); r=(y-m0)/e; S=rng.permuted(np.tile(r,(boot,1)),axis=1)
    if mono: S=S  # refit monopole too
    Pd=S@W@np.linalg.cholesky(C)
    if mono:
        w=1/e; P0=(S@w)**2/np.sum(w*w); dd=(Pd**2).sum(1)-P0
    else: dd=(Pd**2).sum(1)
    pb=(dd>=d).mean()
    sg=norm.isf(chi2.sf(d,3)/2)
    print(f"{label:58s} N={len(y):3d} A={A:5.1f}+-{sA:3.1f} RA={np.degrees(np.arctan2(u[1],u[0]))%360/15:4.1f}h Dec={np.degrees(np.arcsin(u[2])):+4.0f} chi2/N={c1/len(y):4.2f} dchi2={d:5.1f} -> {sg:4.2f} sigma (shuffle p={pb:.5f}, {norm.isf(max(pb,.5/boot)/2):4.2f})")
    return p,C,c0,c1
def marg(X,y,e,label):
    "1D likelihood for the amplitude, flat in amplitude, RA and Dec (1701.08724 style)"
    W=X/e[:,None]; F=W.T@W; b=W.T@(y/e); A=np.linspace(0,25,501)
    ra,de=np.meshgrid(np.arange(0,360,3.),np.arange(-90,90.1,2.)); U=vec(ra.ravel(),de.ravel())
    g=U@b; h=np.einsum('ij,jk,ik->i',U,F,U); L=A[:,None]*g-.5*A[:,None]**2*h; mx=L.max(); P=np.exp(L-mx)
    for nm,w in (('flat in Dec',np.ones(len(g))),('flat on sky',np.cos(de.ravel()*D2R))):
        q=P@w; q/=q.max(); i=q.argmax(); print(f"     {label}: marginal amplitude, {nm}: peak {A[i]:.1f}, L(0)/Lmax={q[0]:.2e} -> {np.sqrt(-2*np.log(q[0])):.2f} sigma")
def srand(v,hc): return np.where(K['vlt'],v,np.where(K['flag']==2,hc,0.))
X=vec(K['ra'],K['de'])
S=np.sqrt(K['e']**2+srand(8.82,16.68)**2); Sm=np.sqrt(K['e']**2+srand(9.05,16.30)**2)
if __name__=='__main__':
    XD=vec(*zip(*[J(n) for n,_,_ in ded])); yD=np.array([d[1] for d in ded]); eD=np.array([d[2] for d in ded])
    print('dedicated 20: chi2 about zero =',round(np.sum((yD/eD)**2),1))
    print('--- reproduce King 2012'); g=good
    fit(X[g],K['y'][g],S[g],0,'King 293, dipole only (paper 10.2, 4.14)'); fit(X[g],K['y'][g],Sm[g],1,'King 293, dipole+monopole (paper 9.7, 4.06)')
    marg(X[g],K['y'][g],S[g],'King')
    print('--- Martins & Pinho: add 20 with quoted errors (paper: 5.6+-1.8, 16.9h, -43, 2.3 sigma)')
    fit(XD,yD,eD,0,'20 alone, dipole only (paper <2.3)')
    XX=np.r_[X[g],XD]; Y=np.r_[K['y'][g],yD]
    for s in (0,2,4.79,9.05):
        E=np.r_[S[g],np.hypot(eD,s)]; fit(XX,Y,E,0,f'293+20, extra error {s} on the 20'); 
        if s in(0,9.05): marg(XX,Y,E,f'extra {s}')
    print('--- Wilczynska 2020 (paper: 7.2+-1.6 or 7.0+-1.6, 16.8-17.1h, -57 to -64, 3.7-3.9 sigma)')
    XW=vec(*zip(*[J(w[0]) for w in w15])); yW=np.array([w[2] for w in w15]); eW=np.array([w[3] for w in w15])
    drop=np.zeros(len(g),bool)
    for n,z,_,_ in w15:
        r,d=J(n)
        drop|=(np.abs(K['ra']-r)<1)&(np.abs(K['de']-d)<1)&(np.abs(K['z']-z)<.0025)&K['vlt']
    k=g&~drop; print('King systems replaced:',int((drop&g).sum()))
    for s in (0,9.05):
      for sw in (4.79,9.05):
        for mono in (0,1):
            E=np.r_[(Sm if mono else S)[k],np.hypot(eD,s),np.hypot(eW,sw)]
            fit(np.r_[X[k],XD,XW],np.r_[K['y'][k],yD,yW],E,mono,f'King+W15+20: extra {s} on 20, {sw} on W15, mono={mono}')
    print('--- do the 20 agree with the King dipole?')
    p,C,_,_=fit(X[g],K['y'][g],S[g],0,'King again'); pr=XD@p; cov=np.diag(eD**2)+XD@C@XD.T
    print('chi2 of 20 against King prediction incl. its error:',round((yD-pr)@np.linalg.solve(cov,yD-pr),1),' against zero:',round(np.sum((yD/eD)**2),1))
    uu=p/np.linalg.norm(p); c=XD@uu; a=np.sum(c*yD/eD**2)/np.sum(c*c/eD**2); print(f'amplitude of the 20 along the King axis: {a:.1f}+-{np.sum(c*c/eD**2)**-.5:.1f}')
    print('--- separate telescope offsets instead of one monopole (King 293)')
    Z=np.c_[X[g],K['vlt'][g]*1.,(~K['vlt'][g])*1.]; e=Sm[g]; y=K['y'][g]
    def c2(M): W=M/e[:,None]; q,_,_,_=np.linalg.lstsq(W,y/e,rcond=None); return np.sum((y/e-W@q)**2),q
    ca,qa=c2(Z); cb,qb=c2(Z[:,3:]); cz,_=c2(np.ones((len(y),1)))
    print(f'one offset {cz:.1f}; two offsets {cb:.1f} (VLT {qb[0]:.1f}, Keck {qb[1]:.1f}); two offsets+dipole {ca:.1f}, A={np.linalg.norm(qa[:3]):.1f}: dipole over two offsets dchi2={cb-ca:.1f} -> {norm.isf(chi2.sf(cb-ca,3)/2):.2f} sigma')
    k=g&~K['vlt']; vv=g&K['vlt']; ek,ev=Sm[k],Sm[vv]
    W=np.c_[X[vv],np.ones(vv.sum())]/ev[:,None]; q=np.linalg.lstsq(W,K['y'][vv]/ev,rcond=None)[0]
    pk=X[k]@q[:3]; yk=K['y'][k]; w=1/ek**2; c=lambda r:np.sum(r*r*w); off=lambda r:r-np.sum(r*w)/w.sum()
    print(f'VLT-only dipole+offset carried to Keck: chi2 none {c(yk):.1f}, VLT fit {c(yk-pk-q[3]):.1f}; with Keck free to have its own offset: offset only {c(off(yk)):.1f}, plus VLT dipole {c(off(yk-pk)):.1f}')
    E=np.r_[Sm[g],eD]; z=np.zeros(20); M=np.c_[XX,np.r_[K['vlt'][g]*1.,z],np.r_[(~K['vlt'][g])*1.,z]]/E[:,None]; r=Y/E
    f=lambda M:np.sum((r-M@np.linalg.lstsq(M,r,rcond=None)[0])**2); d=f(M[:,3:])-f(M)
    print(f'293+20 with an offset for each archival telescope: dipole dchi2={d:.1f} -> {norm.isf(chi2.sf(d,3)/2):.2f} sigma, A={np.linalg.norm(np.linalg.lstsq(M,r,rcond=None)[0][:3]):.1f}')
    P=lambda W:W@np.linalg.pinv(W); W1=np.c_[X[g],np.ones(g.sum())]/Sm[g][:,None]; D=P(W1)-P(W1[:,3:]); W2=np.c_[X[g],K['vlt'][g]*1.,(~K['vlt'][g])*1.]/Sm[g][:,None]; D2=P(W2)-P(W2[:,3:])
    rng=np.random.default_rng(2); N=rng.normal(size=(20000,g.sum())); sim=lambda D,R:np.einsum('ij,jk,ik->i',R,D,R)
    print('two telescope offsets and no dipole: chance of a King-size dipole (dchi2>=23.2)',(sim(D,N+np.where(K['vlt'][g],2.1,-5.7)/Sm[g])>=23.2).mean())
    pp=np.linalg.lstsq(W1,K['y'][g]/Sm[g],rcond=None)[0]; print('King dipole true: chance that only dchi2<=6.0 survives two free offsets',(sim(D2,N+W1@pp)<=6.0).mean())
    # how often does a sky with no dipole give a marginal-curve statistic as big as the 293+20 value?
    E=np.r_[S[g],eD]; W=XX/E[:,None]; F=W.T@W; A=np.linspace(0,25,126); ra,de=np.meshgrid(np.arange(0,360,6.),np.arange(-90,90.1,4.)); U=vec(ra.ravel(),de.ravel()); h=np.einsum('ij,jk,ik->i',U,F,U)
    def stat(rows):
        out=[]
        for b in rows@W: L=A[:,None]*(U@b)-.5*A[:,None]**2*h; q=np.exp(L-L.max()).sum(1); out.append(-2*np.log(q[0]/q.max()))
        return np.array(out)
    o=stat((Y/E)[None])[0]; pm=(stat(np.random.default_rng(3).normal(size=(4000,len(Y))))>=o).mean()
    print(f'marginal-curve statistic {o**.5:.2f} sigma; chance with no dipole {pm:.4f} = {norm.isf(pm/2):.2f} sigma')
