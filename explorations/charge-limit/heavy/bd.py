from ident import *
for f in sys.argv[1:]:
    d=pickle.load(open(f,'rb')); g=G2(d['nt'],d['y'],d['De'],d['q'],d['al'],prof=lambda R:(1+R*R)**(-4.)); U=d['U']; s=stress(g,U,d['a']); print(f)
    for r0 in (.3,.6,1.,2.):
        i=np.argmin(abs(g.R-r0)); 
        print('R %.3f'%g.R[i],'z',np.round(g.z[1:7],3),'(Q0-1)/z^3',np.round((U[i,1:7,0]-1)/g.z[1:7]**3,4),'(Q2-1)/z3',np.round((U[i,1:7,2]-1)/g.z[1:7]**3,4),'d3: q0,q1,q2,q4',*[round(float((g.Dz@g.Dzz)[0]@U[i,:,k]/6),4) for k in (0,1,2,4)],'slope',float(g.Dz[0]@U[i,:,0]),float(g.Dzz[0]@U[i,:,0]))
