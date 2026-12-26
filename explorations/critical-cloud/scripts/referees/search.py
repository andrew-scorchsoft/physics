# random + differential-evolution search. python search.py seed minutes
import sys,time,json
from lib import *
seed=int(sys.argv[1]);T=float(sys.argv[2])*60;rng=np.random.default_rng(seed);t0=time.time()
def dec(G,K,Jmax):
    a,b,c=G[:,:K],G[:,K:2*K],G[:,2*K:3*K]
    J=np.where(a>.4,Jmax*((a-.4)/.6)**2,0.);J[:,0]=0
    return J,10**(-4+5*b),np.minimum(1,10**(-4+5*c))
names=['ustab','uany','mstab','many','rebstab','rebany']
best={};
def note(tag,i,val,J,dh,c):
    if val>best.get(tag,(-1,))[0]: best[tag]=(float(val),J.tolist(),dh.tolist(),c.tolist())
nev=0; nviol=0
# phase 1 random
while time.time()-t0<T*0.2:
    K=int(rng.integers(2,12));G=rng.random((400,3*K));J,dh,c=dec(G,K,rng.choice([1,4,12]))
    o=batch(J,dh,c,delta=.03);nev+=400
    for i in range(6):
        v=o[:,i]*np.array(1.);j=int(np.argmax(v));note('rand_'+names[i],i,v[j],J[j],dh[j],c[j])
print('random evals',nev,{k:round(v[0],5) for k,v in best.items()},flush=True)
# phase 2 DE. objective kinds, some excluding neighbourhood of isothermal through penalties
def obj(kind,o,J,dh,c):
    Jt=J.sum(1)
    if kind in('ustab','uany','mstab','many','rebstab','rebany'): return o[:,names.index(kind)]
    # force a big jump inside the stable prefix
    cum=np.cumsum(J+np.pad(dh,((0,0),(1,0)))[:,:-1],1) # h at top of jump k
    ins=cum<o[:,9:10]
    if kind=='jump2': return np.where((np.where(ins,J,0)).max(1)>np.log(2),o[:,0],o[:,0]*.5)
    if kind=='jump1.2': return np.where((np.where(ins,J,0)).max(1)>np.log(1.2),o[:,0],o[:,0]*.5)
    if kind=='jump100': return np.where((np.where(ins,J,0)).max(1)>np.log(100),o[:,0],o[:,0]*.5)
    if kind=='jump2any': return np.where((J*(cum<o[:,11:12])).max(1)>np.log(2),o[:,1],0)
runs=0
while time.time()-t0<T:
    kind=['ustab','uany','many','rebstab','rebany','jump2','jump1.2','jump100','jump2any'][runs%9];runs+=1
    K=int(rng.integers(2,10));NP=int(rng.choice([60,120]));Jm=float(rng.choice([1.5,5,14]))
    G=rng.random((NP,3*K));J,dh,c=dec(G,K,Jm);F=obj(kind,batch(J,dh,c,delta=.03),J,dh,c)
    for g in range(400):
        idx=np.argsort(rng.random((NP,NP)),1)[:,:3];b=int(np.argmax(F));f=rng.uniform(.3,.9,(NP,1))
        base=G[idx[:,0]] if rng.random()<.6 else G+f*(G[b]-G)
        H=base+f*(G[idx[:,1]]-G[idx[:,2]]);H=np.where(rng.random(H.shape)<rng.choice([.3,.9]),H,G)
        H=np.abs(H);H=np.where(H>1,2-H,H).clip(0,1)
        J2,d2,c2=dec(H,K,Jm);o=batch(J2,d2,c2,delta=.03);F2=obj(kind,o,J2,d2,c2);nev+=NP
        nviol+=int((o[:,0]>2.4346).sum()+(o[:,1]>2.51765).sum()+(o[:,3]>1.1824).sum())
        m=F2>=F;G[m]=H[m];F[m]=F2[m]
    J,dh,c=dec(G,K,Jm);b=int(np.argmax(F));note('DE_'+kind,0,F[b],J[b],dh[b],c[b])
    if runs%27==0: print(int(time.time()-t0),runs,nev,'coarse exceed',nviol,{k:round(v[0],5) for k,v in best.items() if k[0]=='D'},flush=True)
print('fine recheck')
for k,(v,J,dh,c) in best.items():
    r=[batch(J,dh,c,delta=d)[0] for d in(.01,.005)]
    print(k,round(v,6),'fine .01/.005 ustab',[round(x[0],6) for x in r],'uany',[round(x[1],6) for x in r],'M',[round(x[3],6) for x in r],'reb',[round(x[4],6) for x in r],[round(x[5],6) for x in r])
json.dump(best,open(f'best{seed}.json','w'));print('evals',nev,'runs',runs,'coarse exceed',nviol)
