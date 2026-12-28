from fc import *
# a solution a little before the fold (on the onset side) for the check in other coordinates
f,out,ds=sys.argv[1],sys.argv[2],float(sys.argv[3]); P,u,a,q2,T,q=loadf(f); L=LU(); refac(P,u,a,q2*1.002,L)
for s in (ds,-ds,ds/3,-ds/3):
    r=arck(P,u,a,q2,T,s,'q2',L,itmax=14)
    if not r[3]: print(s,'fail'); continue
    i=info(P,r[0],a,r[2]); print(s,r[3],'q %.7f T %.4f K %.6g phi %.6f'%(np.sqrt(r[2])/P.Dl,r[4][1],i['K'],i['phi']))
    if 'best' not in dir() or i['phi']<best: best=i['phi']; save(out,P,r[0],a,r[2],u0=u,a0=a,c7=P.c7,ref=P.ref)
