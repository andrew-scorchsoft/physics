"""P57 Part A2/A3, anharmonic lattice medium on 12^3 sites at T=1. D259, independent tester, from FREEZE.md alone.
Fourier-accelerated hybrid Monte Carlo with accept/reject. Copies that differ only in the source share their random
numbers, which makes the *difference* precise; each copy is still an exact simulation with its own accept/reject.
usage: test57_hmc.py MODE SEED SECONDS OUT   MODE: harm | noise | source | ring | ringhard (finer steps)"""
import sys,time,numpy as np
from scipy import fft as sf
c,mus,a,b=1.3,0.7,0.2,0.15; L=12; V=L**3
mode,seed,secs,out=sys.argv[1],int(sys.argv[2]),float(sys.argv[3]),sys.argv[4]
lam,eta=(0.,0.) if mode=='harm' else (.5,.4)
rng=np.random.default_rng(seed)
stiff=np.array([c,mus,mus,mus])
ax=(-3,-2,-1)
k=2*np.pi*np.fft.fftfreq(L); kz=2*np.pi*np.fft.rfftfreq(L); s2=lambda q:4*np.sin(q/2)**2
k2=s2(k)[:,None,None]+s2(k)[None,:,None]+s2(kz)[None,None,:]; k2[0,0,0]=1
ik=1/k2; ik[0,0,0]=0; rk=np.sqrt(k2); rk[0,0,0]=0
keff=stiff if mode=='harm' else np.array([2.0,1.25,1.25,1.25])     # only sets the sampling speed
ke=keff[:,None,None,None]
filt=lambda x,f: sf.irfftn(sf.rfftn(x,axes=ax)*f,s=(L,L,L),axes=ax)
def grad(x,h):                          # dE/dx and E;  x[...,4,L,L,L]
    g=np.zeros_like(x); E=0
    for d in ax:
        D=np.roll(x,-1,d)-x; q=D*D
        p=q[...,:1,:,:,:]; w=q[...,1:,:,:,:].sum(-4,keepdims=True)
        F=D*(stiff[:,None,None,None]+lam*q); F[...,:1,:,:,:]+=eta*D[...,:1,:,:,:]*w; F[...,1:,:,:,:]+=eta*D[...,1:,:,:,:]*p
        g+=np.roll(F,1,d)-F
        E=E+(.5*(stiff[:,None,None,None]*q).sum((-4,-3,-2,-1))+.25*lam*(q*q).sum((-4,-3,-2,-1))+.5*eta*(p*w).sum((-4,-3,-2,-1)))
    return g-h, E-(h*x).sum((-4,-3,-2,-1))
# sources h: E -> E - sum h x,   h_phi = a m,  h_u = b J
def point(m): h=np.zeros((4,L,L,L)); h[0,0,0,0]=a*m; h[0]-=h[0].mean(); return h
ring=np.zeros((4,L,L,L)); l=1            # closed square current loop of side 2 about z, J on sites, sum J=0
for t in range(-l,l):
    for (x,y,i,s) in ((t,-l,1,1),(t,l,1,-1),(l,t,2,1),(-l,t,2,-1)):
        e=(1,0) if i==1 else (0,1); ring[i,x,y,0]+=s/2; ring[i,(x+e[0]),(y+e[1]),0]+=s/2
if mode=='source': vals=[5.,-5.,2.5,-2.5]; H=np.stack([point(m) for m in vals])
elif mode[:4]=='ring': vals=[.5,-.5,20.,-20.,200.,-200.] if mode=='ring' else [60.,-60.,200.,-200.]; H=np.stack([b*J*ring for J in vals])
else: vals=[0.]; H=np.zeros((1,4,L,L,L))
nrep=32//len(vals) if len(vals)>1 else 32
x=np.zeros((nrep,len(vals),4,L,L,L)); nst=12 if mode=='ringhard' else 4; w1=0.1931833275037836   # Omelyan second order
rec=[]; dia=[]; acc=[]; t0=time.time(); it=0; therm=100 if mode=="ring" else 40
gx,Ex=grad(x,H)
far=(6,6,6)
while time.time()-t0<secs:
    tau=(np.pi/2)*rng.uniform(.8,1.2); e=tau/nst
    p=np.sqrt(ke)*filt(rng.standard_normal((nrep,1,4,L,L,L)),rk); p=np.broadcast_to(p,x.shape).copy()
    K0=.5*(p*filt(p,ik)/ke).sum((-4,-3,-2,-1)); y=x.copy(); g=gx
    for n in range(nst):
        p=p-(w1*e)*g if n==0 else p-(2*w1*e)*g
        y=y+(e/2)*filt(p,ik)/ke; g,_=grad(y,H); p=p-(1-2*w1)*e*g
        y=y+(e/2)*filt(p,ik)/ke; g,E=grad(y,H)
    p=p-(w1*e)*g; K1=.5*(p*filt(p,ik)/ke).sum((-4,-3,-2,-1))
    dH=K1+E-K0-Ex; u=np.log(rng.random((nrep,1)))
    ok=u<-dH
    m=ok[...,None,None,None,None]; x=np.where(m,y,x); gx=np.where(m,g,gx); Ex=np.where(ok,E,Ex); it+=1
    if it<=therm: continue
    acc.append(ok.mean(0))
    x-=x.mean(ax,keepdims=True)
    dia.append(np.stack([Ex[:,0],(x[:,0,0]*np.cos(2*np.pi*np.arange(L)/L)[:,None,None]).sum((-3,-2,-1))**2],1))
    if mode in('noise','harm'):
        X=sf.rfftn(x[:,0],axes=ax); C=sf.irfftn(abs(X)**2,s=(L,)*3,axes=ax)/V      # translation averaged <x(0)x(r)>, per field
        rec.append(np.stack([C[:,0],C[:,1:].mean(1)],1).astype('f4'))
    elif mode=='source': rec.append(x[:,:,0].astype('f4'))
    else: rec.append((x*ring).sum((-4,-3,-2,-1)))                                  # sum_i J_i u_i / J
rec=np.array(rec); dia=np.array(dia); acc=np.array(acc).mean(0)
if mode[:4]!='ring':                         # average over the 48 cube symmetries: keep sorted |r| classes
    f=np.minimum(np.arange(L),L-np.arange(L)); q=np.sort(np.stack(np.meshgrid(f,f,f,indexing='ij'),-1).reshape(-1,3),1)[:,::-1]
    code=q@[100,10,1]; cl,inv,cnt=np.unique(code,return_inverse=True,return_counts=True)
    r=rec.reshape(-1,V); o=np.zeros((len(r),len(cl)))
    for j in range(len(cl)): o[:,j]=r[:,inv==j].mean(1)
    rec=o.reshape(rec.shape[:-3]+(len(cl),))
else: cl=np.zeros(1)
np.savez(out,rec=rec,dia=dia,acc=acc,cl=cl,vals=vals,seed=seed)
print(mode,'seed',seed,'traj',len(rec),'x',nrep,'accept',np.round(acc,3),'time',round(time.time()-t0))
