"""F2 final referee: changing the deep core (z>31 to 40, i.e. depth ln z) barely changes the growth at a rigid flat wall at z=1."""
import numpy as np
# flat wall at z=1, Dirichlet, core replaced at z=zc by three different inner conditions; chi=z^{3/2}f, f_tt=f_zz-(m2+15/4)/z^2 f
def evolve(zc,bc,m2,T,h=.04,extra=0.):
    z=np.arange(1,zc+h/2,h);V=(m2+3.75)/z**2+extra*(z>30);f=np.where((z<8),np.sin(np.pi*(z-1)/7),0.);g=f.copy();dt=h*.8
    f[0]=0;out=[]
    def L(f):
        r=np.zeros_like(f);r[1:-1]=(f[2:]-2*f[1:-1]+f[:-2])/h**2-V[1:-1]*f[1:-1];return r
    old=f-0;new=f+.5*dt*dt*L(f);k=1
    while k*dt<T:
        nn=2*new-old+dt*dt*L(new);nn[0]=0;nn[-1]=0 if bc=='D' else nn[-2]
        old,new=new,nn;k+=1
        if k%int(10/dt)==0: out.append((k*dt,new[1]/h))
    return np.array(out)
m2=-7.2;A=evolve(200,'D',m2,150)
for nm,b in(('Neumann at z=40',evolve(40,'N',m2,150)),('potential step +5 for z>30',evolve(200,'D',m2,150,extra=5.)),('Dirichlet at z=31',evolve(31,'D',m2,150))):
    n=len(b);print('core change:',nm,' wall gradient ratio to pure vacuum at t=',np.round(A[:n,0],0),np.round((b[:,1]/A[:n,1]),6))
i=slice(-5,None);print('growth rate at wall (x L):',np.polyfit(A[i,0],np.log(abs(A[i,1])),1)[0],' K_inu zero 0.34588')
