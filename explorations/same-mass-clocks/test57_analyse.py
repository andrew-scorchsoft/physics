"""P57 Parts A2, A3: errors and verdicts. D259, independent tester. usage: test57_analyse.py DIR
DIR holds the output of (test57_hmc.py MODE SEED SECONDS DIR/NAME.npz):
 harm 25916 60 harm1 | noise 25911 110 noise1 | noise 25917 110 noise2 | source 25912 110 source1 | source 25913 110 source2
 ring 25914 150 ring1 | ring 25918 150 ring2 | ringhard 25921 200 hard1 | ringhard 25922 200 hard2
and of test57_metropolis.py 25915 110 DIR/metro.npz. Runs stop on the clock, so digits vary with machine speed."""
import sys,numpy as np
D=sys.argv[1]+'/'; a,b=.2,.15; load=lambda n:np.load(D+n+'.npz')
def tau(x):                               # integrated autocorrelation time in recorded steps, x[t,chain], self-consistent window
    x=x-x.mean(0); n=len(x); v=(x*x).mean(); t=.5
    for k in range(1,n//4):
        t+=(x[k:]*x[:-k]).mean()/v
        if k>5*t: break
    return t
def blocks(x,nb=8):                       # x[t,chain,...] -> independent block means [nb*chain,...]
    n=len(x)//nb*nb; return x[:n].reshape((nb,-1)+x.shape[1:]).mean(1).reshape((-1,)+x.shape[2:])
def est(xs):                              # combine runs; error from blocks, for several block lengths
    m=np.concatenate([blocks(x,4) for x in xs]).mean(0); e=[np.concatenate([blocks(x,nb) for x in xs]).std(0,ddof=1)/np.sqrt(sum(nb*x.shape[1] for x in xs)) for nb in(2,4,8,16)]
    return m,np.max(e,0),np.array(e)
cl=load('noise1')['cl']; r=np.sqrt((cl//100)**2+(cl//10%10)**2+(cl%10)**2)
far=lambda x:x-x[...,-1:]
print('autocorrelation times (recorded steps): energy, slowest phi mode, link-size covariance')
for n in('harm1','noise1','noise2','source1','source2','ring1','ring2'):
    z=load(n); d=z['dia']; x=z['rec']; print(' ',n,'steps',len(x),[round(tau(d[...,j]),2) for j in(0,1)], [round(tau(x[...,-1] if n[0]=='r' else (x[:,:,0,1]-x[:,:,0,-1])),2)],'accept',z['acc'].round(3))
z=load('metro')['rec']; print('  metro steps',len(z),round(tau(z[...,1]-z[...,-1]),2))
# exact harmonic check of the sampler
z=load('harm1'); L=12; k=4*np.sin(np.pi*np.arange(L)/L)**2; k2=k[:,None,None]+k[None,:,None]+k[None,None]; k2[0,0,0]=1; G=1/k2; G[0,0,0]=0; G=np.fft.ifftn(G).real
ex=np.array([G[c//100,c//10%10,c%10] for c in cl])
for j,s in((0,1.3),(1,.7)):
    m,e,_=est([far(z['rec'][:,:,j])]); q=(m-far(ex/s))[:-1]/e[:-1]; print('harmonic check field',j,'worst |pull|',abs(q).max().round(2),'rms',np.sqrt((q**2).mean()).round(2))
# noise: -Cov(y_i,y_j)/T, y=-a phi.  shift: dy_j/m from +-m and +-m/2
N=[-a*a*far(load(n)['rec'][:,:,0]).astype(float) for n in('noise1','noise2')]
M=[-a*a*far(load('metro')['rec']).astype(float)]
src=[load(n) for n in('source1','source2')]
S=[-a*far(z['rec'][:,:,0]-z['rec'][:,:,1]).astype(float)/10 for z in src]; H=[-a*far(z['rec'][:,:,2]-z['rec'][:,:,3]).astype(float)/5 for z in src]
P=[(z['rec'][:,:,0]*1.).astype(float) for z in src]
n,ne,_=est(N); mt,me,_=est(M); s,se,sb=est(S); h,he,hb=est(H); ho=-a*a*far(ex/1.3)
print('dy(r)-dy(far), per unit mass, x1e4. sites | shift m=5 | shift m=2.5 | noise (HMC) | noise (Metropolis) | harmonic value | pulls: shift-noise, half-noise, Metropolis-noise')
good=[]
o=np.argsort(r)
for i in o[1:-1]:
    if r[i]>5.5: continue
    p=[(s[i]-n[i])/np.hypot(se[i],ne[i]),(h[i]-n[i])/np.hypot(he[i],ne[i]),(mt[i]-n[i])/np.hypot(me[i],ne[i])]
    ok=max(se[i],he[i],ne[i])/abs(n[i])<.05; good.append((ok,abs(p[0]),abs(p[1])))
    if cl[i] in(100,110,111,200,210,220,300,222,400,330,500): print(f'{cl[i]:4d} | {1e4*s[i]:.4f}({1e4*se[i]:.4f}) | {1e4*h[i]:.4f}({1e4*he[i]:.4f}) | {1e4*n[i]:.4f}({1e4*ne[i]:.4f}) | {1e4*mt[i]:.4f}({1e4*me[i]:.4f}) | {1e4*ho[i]:.4f} | {p[0]:+.2f} {p[1]:+.2f} {p[2]:+.2f} | err<5%: {ok}')
good=np.array(good); g=good[good[:,0]==1]; print('separations with all errors <5%:',len(g),' worst pull m:',g[:,1].max().round(2),' worst pull m/2:',g[:,2].max().round(2),' m=5 vs 2.5 max rel diff',abs(s/h-1)[:-1][r[:-1]<4].max().round(4))
print('A2',"PASS" if len(g)>=3 and g[:,1:].max()<3 else "FAIL")
# covariance check with block length, separation 100
i=list(cl).index(100); print('error of shift at (100) for 2,4,8,16 blocks per chain, x1e4:',(1e4*sb[:,i]).round(4))
z=[load(n) for n in('ring1','ring2')]; print('ring: J, sum J.(<h0>_J-<h0>_-J), error, sigmas, response per J^2')
for j,J in enumerate((.5,20.,200.)):
    x=[b*J*(q['rec'][:,:,2*j]-q['rec'][:,:,2*j+1]) for q in z]; m,e,_=est(x); each=[est([q])[0]/J/J for q in x]
    print(f'  {J:6g} {m:.5g} {e:.2g} {m/e:.0f} sigma  {m/J/J:.6f}  runs {each[0]:.6f} {each[1]:.6f}  halves {np.mean([q[:len(q)//2].mean() for q in x])/J/J:.6f} {np.mean([q[len(q)//2:].mean() for q in x])/J/J:.6f}')
print('finer steps, separate runs (these replace J=200 above, which had not converged):')
z=[load(n) for n in('hard1','hard2')]
for j,J in enumerate((60.,200.)):
    x=[b*J*(q['rec'][:,:,2*j]-q['rec'][:,:,2*j+1]) for q in z]; m,e,_=est(x)
    print(f'  {J:6g} {m:.6g} {e:.2g} {m/e:.0f} sigma  {m/J/J:.6f}  runs {est([x[0]])[0]/J/J:.6f} {est([x[1]])[0]/J/J:.6f}  tau {tau(x[0]):.2f}')
