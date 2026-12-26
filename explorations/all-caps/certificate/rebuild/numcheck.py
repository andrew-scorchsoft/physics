# compare CAPD enclosures at point parameters with a separate mpmath calculation that does NOT use (16):
# integrates the unscaled v,y,z,t of three neighbouring stars and forms c and Om from definition (14) by finite differences.
import subprocess,random,sys
from mpmath import mp,mpf,mpc,sqrt,sin,cos,tan,exp,pi,log
import numpy as np
mp.dps=30
from scipy.integrate import solve_ivp
random.seed(7); pts=[(1.0,1.0),(2**-10,.5),(2**-20,.96875)]+[(random.randint(1,1024)/1024,random.randint(8,1024)/1024) for _ in range(27)]
open('pts.txt','w').write(''.join('%r %r\n'%p for p in pts)); subprocess.run(['./prove','-p','pts.txt','pts.out'],check=True)
def star(s,pc,ec,xs):  # unscaled structure in rho units; state v,y/rho..: use lnr=x ; eps0=ec-pc/s fixed
    # 4pi=1 units: v,y,t ; z=e0 r^2+y/s
    e0=ec-pc/s
    def f(x,u):
        v,y,t=u; r2=np.exp(2*x); z=e0*r2+y/s; q=np.sqrt(1-2*v); g=(v+y)/q**2; n=q*g;a=q+n
        N=2*y-n*n+z-v; r=(1+2*y)*np.sin(t)**2+(1-2*n*n)*np.sin(t)*np.cos(t)+2*np.cos(t)**2
        return [z-v,2*y-(y+z)*g,(r/a-N/n*np.sin(2*t))/q]
    X0=-11.+.5*np.log(s); r2=np.exp(2*X0)
    # start series: v=ec r2/3, y=pc r2 , t=pi/4 (error O(r2)=3e-10, attracted)
    v0=ec*r2/3; y0=pc*r2-(pc+ec)*(ec/3+pc)*r2*r2/2
    return solve_ivp(f,(X0,xs[-1]+.02),[v0,y0,np.pi/4],method='DOP853',rtol=1e-13,atol=[1e-22*s,1e-22*s*s,1e-13],dense_output=True,max_step=.1).sol
worst=0; nchk=0; miss=0; cmax=0
cur=None; data=[]
for line in open('pts.out'):
    if line[0]=='#': cur=tuple(map(float,line.split()[1:])); rows=[]; data.append((cur,rows))
    elif line[0]=='e': assert line.split()[1]=='1'
    else: rows.append(list(map(float,line.split())))
for (s,th),rows in data:
    if not rows: continue
    # units: 4 pi eps_c =1 ; rho_s=r^2/s ; p_c=s th
    X=[.5*np.log(s*w[11]) for w in rows]
    pc=s*th; d=2e-5; 
    S0=star(s,pc,1.,X); Sp=star(s,pc*(1-d),1.,X); Sm=star(s,pc*(1+d),1.,X) # theta varied at fixed eps_c
    e0=1-pc/s
    for x,w in zip(X,rows):
        r2=np.exp(2*x); rho=r2/s
        v,y,t=S0(x); q=np.sqrt(1-2*v); n=(v+y)/q; a=q+n; z=e0*r2+y/s; P=2*y-n*n
        # partial derivatives of t,Z w.r.t. (v,y) : from d/dx along star and variation at fixed x
        xx=1e-4; F=[ (S0(x+xx)-S0(x-xx))/(2*xx), (Sp(x)-Sm(x))/2 ]
        J=np.array([[F[0][0],F[0][1]],[F[1][0],F[1][1]]])  # rows: x, theta ; cols dv,dy
        zz=np.array([ (2*e0*r2+F[0][1]/s), F[1][1]/s+pc*d/s*r2 ]); tt=np.array([F[0][2],F[1][2]])
        # d_a: at fixed v, dy=q da
        D=J[0,0]*J[1,1]-J[0,1]*J[1,0]
        ty=(J[0,0]*tt[1]-J[1,0]*tt[0])/D; zy=(J[0,0]*zz[1]-J[1,0]*zz[0])/D
        r=(1+2*y)*np.sin(t)**2+(1-2*n*n)*np.sin(t)*np.cos(t)+2*np.cos(t)**2
        c=a*(n*q*ty+np.sin(2*t))/r; Om=-n*q*zy/(z-v)
        vals=[v/(s*rho),y/(s*s*rho),t,Om,c]
        for i,val in enumerate(vals):
            lo,hi=w[1+2*i],w[2+2*i]; tol=[1e-8,1e-8/ min(1,s),1e-7,1e-4,1e-4][i]*max(1,abs(val)); nchk+=1
            wid=hi-lo; exc=max(lo-val,val-hi,0); worst=max(worst,exc/tol)
            if exc>tol: miss+=1; print('MISS',s,th,'x',x,'comp',i,val,lo,hi)
print('stars',len(data),'values',nchk,'outside(beyond finite-difference tolerance)',miss,'worst excess/tol',worst)
