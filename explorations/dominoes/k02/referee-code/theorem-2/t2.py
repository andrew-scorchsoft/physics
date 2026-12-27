from m import *
import cmath, sympy as sp
near=lambda ev,L:['%.1e'%abs(ev-x).min() for x in L]
print('== Laufer, xi_B general, both sheets, all l')
for eps,th,xB in((.9,.4,.137+.071j),(1.82,.5,.137+.071j),(2.5,.35,.05-.1j)):
  om=eps*np.exp(1j*pi*th)
  for eta in(-1,1):
    w=om-eta/2; D=[w/2,.75*w,w/2+xB,w/2-xB]
    a=[d.real-d.imag/om.imag*om.real for d in D]
    if not all(0<-eta*z<1 for z in a): print(eps,eta,'outside region',np.round(a,3)); continue
    s=np.exp(eta*2j*pi*w/(4*om)); q=np.exp(-2j*pi/om)
    pred=[(1-s**(3*l))*(1-s**(7*l))/((1+s**(4*l))**2*(1+s**(2*l))) for l in(1,2,3)]
    o=[]
    for N in(4,8,16):
      nd=[('A',N),('A',2*N)]
      F,P=Fprime(nd,[(wts(nd,'adj',1),D[0]),(wts(nd,'adj',1),D[1]),(-wts(nd,'bif',0,1),D[2]),(wts(nd,'bif',0,1),D[3])],om,eta)
      ev=np.linalg.eigvals(F)
      # blocks: det S_l from symbol
      o.append('inv %.4f'%inv(F,P))
    Y=[np.exp(-2j*pi*(d if eta<0 else d+1)/om) for d in D]; Y=Y if eta<0 else [q/y for y in Y]
    d=[]
    for l in(1,2,3):
      f=lambda y:y**l;Q=q**l
      S11=1-sum(f(y)-Q/f(y) for y in Y[:2])/(1-Q); d.append(S11-(f(Y[2])-Q/f(Y[3]))*(f(Y[3])-Q/f(Y[2]))/(1-Q)**2)
      # each det's two eigenvalues must be in the spectrum
      tr=1+S11; r=np.roots([1,-tr,d[-1]]); o.append(near(ev,r))
    print(eps,eta,'|s|=%.3f'%abs(s),'formula err',['%.0e'%abs(x-y) for x,y in zip(d,pred)],o)
s=sp.symbols('s'); print('sympy',sp.factor(1-(s**2+s**3-s**5-s**6)/(1-s**8)-s**4/(1+s**4)**2-(1-s**3)*(1-s**7)/((1+s**4)**2*(1+s**2))))
print('== single su(N), 3(A+Abar)+6(fund+antifund), r=2/3: anomaly free, b0=0')
om0=-2j*pi/(3*(cmath.log(2-3**.5)+1j*pi/3))
for d in(0,.01):
  om=om0+d;D=2/3*(om+.5);o=[]
  for N in(6,12,24,48):
    nd=[('A',N)];A=wts(nd,'asym',0);f=wts(nd,'fund',0)
    F,P=Fprime(nd,[(A,D)]*3+[(-A,D)]*3+[(f,D)]*6+[(-f,D)]*6,om,-1);ev=np.linalg.eigvals(F);o.append('N=%d inv %.3g min|ev| %.1e'%(N,inv(F,P),abs(ev).min()))
  y=np.exp(-2j*pi*D/om);a=y/(1+y+y*y);print(' shift',d,'block evs 1+-3a',1+3*a,1-3*a,o)
print('== su(N): adj+(S,Sbar)+(A,Abar): predicted block evs 1-3a,1+a')
om=1.1*np.exp(.42j*pi);D=2/3*(om+.5);y=np.exp(-2j*pi*D/om);a=y/(1+y+y*y)
for N in(12,24,48):
  nd=[('A',N)];A=wts(nd,'asym',0);S=wts(nd,'sym',0)
  F,P=Fprime(nd,[(wts(nd,'adj',0),D),(A,D),(-A,D),(S,D),(-S,D)],om,-1);ev=np.linalg.eigvals(F);print(N,'dist to 1-3a,1+a,naive 1-a:',near(ev,[1-3*a,1+a,1-a]))
print('== mixed su(N)+usp(2M), (N,2M)+(Nbar,2M), distinct Delta; 3x3 block on e^{+-},sin')
om=1.3*np.exp(.45j*pi);q=np.exp(-2j*pi/om);D1=.4*(om+.5)+.03;D2=.7*(om+.5)-.02j
for eta in(-1,):
  c=lambda D,m:(-2j*pi/om)*(np.exp(-2j*pi*D*m/om)/(1-q**m)) if m>0 else (2j*pi/om)*((q/np.exp(-2j*pi*D/om))**(-m)/(1-q**(-m)))
  # r(t)=sum c'_m e^{2 pi i m t}: y^l e^{-2pi i l t} -> m=-l ; (q/y)^l e^{2 pi i l t} -> m=+l
  rh=lambda D,m:c(D,-m)
  for N,M in((12,12),(24,24),(48,48)):
    nd=[('A',N),('C',M)];W=wts(nd,'bifv',0,1);W2=W.copy();W2[:,:N]*=-1
    F,P=Fprime(nd,[(W,D1),(W2,D2)],om,eta);ev=np.linalg.eigvals(F)
    pa=eta*om/2j/pi/N;PC=2*(M+1);pc=eta*om/2j/pi/PC;L=1;B=np.eye(3,dtype=complex)
    for s,D in((1,D1),(-1,D2)):
      # row a: s P_C sum_m rh e^{2 pi i m s x} vhat(-m), vhat(+-L)=+-g/2i
      for m in(L,-L): B[0 if m*s==L else 1,2]+=pa*s*PC*rh(D,m)*(-np.sign(m))/2j
      # row c: s N sum_{pm} pm r(s x_j + pm x_c) v_j, v=e^{2 pi i n x}: m s=-n
      for i,n in((0,L),(1,-L)):
        m=-n*s; B[2,i]+=pc*s*N*rh(D,m)*2j*np.sign(m)
    print(N,'block evs in spectrum',near(ev,np.linalg.eigvals(B)))
print('== finite N zeros of det near omega*')
def dt(om,N):
  nd=[('A',N)]*2;D=2/3*(om+.5);F,P=Fprime(nd,[(wts(nd,'bif',0,1),D)]*3+[(wts(nd,'bif',1,0),D)]*3,om,-1);ev=np.linalg.eigvals(F);return ev[abs(ev).argmin()]
for N in(4,5,6,7,8,10,12):
  a,b=om0+1e-3,om0+2e-3
  fa,fb=dt(a,N),dt(b,N)
  for _ in range(30):
    if abs(fb-fa)==0 or abs(fb)<1e-15:break
    a,b,fa=b,b-fb*(b-a)/(fb-fa),fb;fb=dt(b,N)
  print(N,'zero at',b,'distance %.2e'%abs(b-om0),'residual %.0e'%abs(fb))
