from fail import *
from sheets3 import run
# sign of the first-order effect of a small SLOW jump on Psi_{kappa*} along the extremal linear star
for s,J0 in ((1.,1.),(1/3,.6),(.1,.3),(.6,1.)):
    k=1/s
    try:
        hh=np.linspace(.05,1.2 if s>.5 else .7,60); xt=[linstar(h,k).y[3,-1] for h in hh]; i=[j for j in range(59) if xt[j]>0 and xt[j+1]<=0][0]
        hs=brentq(lambda h:linstar(h,k).y[3,-1],hh[i],hh[i+1],xtol=1e-13)
    except Exception as e: print(s,'fail',e); continue
    u=linstar(hs,k).y[:,-1]; C,z=u[0],u[2]; d=1e-4;a,b=[linstar(q,k).y[:,-1] for q in(hs-d,hs+d)]
    ks=-(b[0]-a[0])/(b[3]-a[3]) # slope in X_T
    t,U,LA,LJ,ex=run(C,z,0.,k,s,1); g0=C/(1-2*C); f=z/g0
    m=[1e9,0];ms=[1e9,0];out=[]
    for i in range(1,len(t)):
        V,Y,Z,X=U[:4,i]; A=U[4:8,i]; B=U[8:12,i]*f*(g0/z)  # dX_T = dJ*g0/z at J=0
        q=A+ks*B; g=(V+Y)/(1-2*V);W=Y+Z
        P=W*g*q[2]-X*(g-X)*q[3]; Ps=W*g*q[2]-X*g*q[3]
        out.append((t[i],P/(W*g),Ps/(W*g)))
    out=np.array(out); print('s %.3f C* %.6f h* %.5f'%(s,C,hs)); 
    for i in range(0,len(out),max(1,len(out)//18)): print('  t %.3f rapid %.4g slow %.4g'%tuple(out[i]))
    print('  min slow',out[out[:,2].argmin()])
