exec(open('lib.py').read())
h=.01; n=grid(h)
def ref(k,D,ca,f):
    K=np.repeat(k,f,1);C=np.repeat(ca,f,1);E=np.zeros_like(K);E[:,::f]=D;return crit(K,E,C,h/f)[0]
# isothermal, sliding node position via v0
o=np.ones((1,n)); vs=2.43450306530
for f in (1,2,4):
    print('isothermal max stable v - v*, best of 400 node offsets, h/%d'%f, max(ref(o,0*o,o,f)[0]-vs if 0 else crit(np.ones((1,n*f)),np.zeros((1,n*f)),np.ones((1,n*f)),h/f,v0=1e-3*np.exp(2*h/f*s/400))[0][0]-vs for s in range(400)))
t=time.time(); hits=[]; tot=0
while time.time()-t<330 and len(hits)<12:
    k,D,ca=prof(2000,rng.random()<.3); b,_=crit(k,D,ca,h); tot+=2000
    for i in np.where(b>vs)[0]:
        hits.append(b[i]); print('hit %.3e'%(b[i]-vs),'refined',*['%.3e'%(ref(k[i:i+1],D[i:i+1],ca[i:i+1],f)[0]-vs) for f in(2,4,8,16)],'max k-1 %.1e jump %.1e min cad %.2f'%(k[i].max()-1,D[i].max(),ca[i].min()),flush=True)
print(tot,len(hits))
