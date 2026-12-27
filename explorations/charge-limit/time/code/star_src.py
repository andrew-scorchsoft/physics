# cone from a point inside the star: do its rays cross before the boundary / far region?
from rays import *
def fan(s,Z0,n=61,T=40.):
    al=np.linspace(0.005,np.pi-.005,n); r0=1e-7*np.sin(al); hr,hz,hm=s.h(np.abs(r0),Z0+0*r0); u=np.array([np.sin(al),np.cos(al)])
    D=hr*hz-hm**2; gr,gz,gm=hz/D,hr/D,-hm/D; p=gr*u[0]+gm*u[1]; q=gz*u[1]+gm*u[0]; N=np.sqrt(p*u[0]+q*u[1]); out=[]
    te=np.linspace(0,T,2001)
    for i in range(n):
        ev=lambda t,y:y[1]-2e-3; ev.terminal=True
        k=solve_ivp(s.rhs,(0,T),np.array([1e-7*np.sin(al[i]),Z0,p[i]/N[i],q[i]/N[i]]),rtol=1e-8,atol=1e-10,method='DOP853',t_eval=te,events=ev); out.append(k)
    return al,out,te
if __name__=='__main__':
    for f in sys.argv[1:]:
        s=Opt(f); Zz=np.linspace(1,3,2001); z0=Zz[np.argmax(s.Phi.ev(np.log(Zz),0*Zz))] if s.Phi.ev(np.log(1.86),0)>1e-3 else 1.86
        al,o,te=fan(s,z0); print(f,'a=%.4f source Z=%.3f'%(s.a,z0)); neg=[]
        for i,k in enumerate(o):
            if (k.y[0]<-1e-9).any(): neg.append(('axis',round(np.degrees(al[i]),1)))
        # neighbour crossing: sign of cross product of tangent and separation
        cr=[]
        for i in range(len(o)-1):
            m=min(o[i].y.shape[1],o[i+1].y.shape[1]); A,B=o[i].y[:,:m],o[i+1].y[:,:m]; dr,dz=B[0]-A[0],B[1]-A[1]
            vr=np.gradient(A[0]) ; vz=np.gradient(A[1]); w=vz*dr-vr*dz; j=np.where(w[5:]<0)[0]
            if len(j): cr.append((round(np.degrees(al[i]),1),round(te[j[0]+5],2),round(A[0][j[0]+5],3),round(A[1][j[0]+5],3)))
        hit=[(round(np.degrees(al[i]),0),round(k.t[-1],2),round(k.y[0][-1],3)) for i,k in enumerate(o) if k.status==1]
        print('  rays back to axis:',neg[:6],'| neighbour crossings (angle,t,r,Z):',cr[:8],len(cr)); print('  reach boundary: %d of %d, times %s to %s; first angles'%(len(hit),len(o),min(h[1] for h in hit),max(h[1] for h in hit)),hit[:3],flush=True)
