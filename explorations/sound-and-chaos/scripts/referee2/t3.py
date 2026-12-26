import sys; sys.argv=['x','1']
src=open('t2f.py').read(); exec(src)
n=2;d=3;s1,s2=1.,.8
for k,c,ph in [(0.20884787088741388,[0.06553655,-0.16829864,0.0819382],[1.27709189,2.49612693]),(0.163765357837072,[0.04982394,-0.04885272,0.03943826],[2.27570709,1.81896141])]:
    m=[-s1*(d-s1)/2,-s2*(d-s2)/2]
    U=lambda x,y:-n*d+m[0]*x*x+m[1]*y*y+c[0]*x**4+c[1]*y**4+4*c[2]*x*x*y*y
    dU=lambda x,y:(2*m[0]*x+4*c[0]*x**3+8*c[2]*x*y*y,2*m[1]*y+4*c[1]*y**3+8*c[2]*x*x*y)
    for L in (5.,7.,9.):
        xs=np.linspace(-1e-3,-L,2500); al=lambda Y:np.array([coef(n,s1,xs[-1],Y[0,-1],Y[2,-1])[0],coef(n,s2,xs[-1],Y[1,-1],Y[3,-1])[0]])
        h=1e-4; J=[];X=[];gT=[]; Y0,T0,dl=sol2(U,dU,k,n,np.array(ph),L,xs)
        for i in (0,1):
            e=np.eye(2)[i]*h; A,TA,_=sol2(U,dU,k,n,ph+e,L,xs); B,TB,_=sol2(U,dU,k,n,ph-e,L,xs); X.append((A[:2]-B[:2])/(2*h)); J.append((al(A)-al(B))/(2*h)); gT.append((TA-TB)/(2*h))
        J=np.array(J).T; det=X[0][0]*X[1][1]-X[0][1]*X[1][0]; dph=np.linalg.solve(J,np.array([s1,s2])*al(Y0))
        nd=det*np.exp(-(s1+s2)*xs)
        i=np.where(det[1:]*det[:-1]<0)[0]
        print(L,'cs2',(1-np.dot(gT,dph))/n,'detJ',np.linalg.det(J),'J',J.round(4).tolist(),'min normalised det',nd.min(),'at x',xs[nd.argmin()],'last',nd[-1],'crossings',xs[i])
