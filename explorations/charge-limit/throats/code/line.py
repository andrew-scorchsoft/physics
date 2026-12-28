import sys;from shoot import *
# follow tuned line u(phi0) (edge between '-' and non '-' on the large-u side) and look at geometry
L=Lib('libd2.so');D,x=float(sys.argv[1]),sys.argv[2];L.setp(D,x,1e-12)
ps=np.linspace(float(sys.argv[3]),float(sys.argv[4]),int(sys.argv[5]));u1,u2=float(sys.argv[6])*D,float(sys.argv[7])*D
for p in ps:
    us=np.linspace(u1,u2,600);c=[L.cls(p,u) for u in us]
    i=[k for k in range(599) if c[k]==-1 and c[k+1]!=-1]
    if not i: print(p,'none');continue
    for k in i[:1]:
        a,b=us[k],us[k+1]
        for _ in range(60):
            m=(a+b)/2
            if L.cls(p,m)==-1:a=m
            else:b=m
        o=[]
        for z in (a,b):
            t=L.traj(p,z);j=np.argmin(t[:,2]);kk=np.argmin(abs(t[:,2])/t[:,1]+t[:,6]**2+t[:,7]**2);jj=min(kk+0,len(t)-1);R=t[j,1];o+=['| c%d Pmin=%.4g R=%.4g phi=%.3g s=%.3g R_end=%.3g'%(L.cls(p,z),t[j,2],R,t[j,6],t[j,0],t[-1,1])]
        print('%.5f u=%.9f'%(p,a/D),*o)
