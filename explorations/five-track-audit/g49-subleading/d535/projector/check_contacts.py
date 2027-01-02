#!/usr/bin/env python3
"""b-less contacts of Q_B(X0 H), H = b0(1-P0)K_v/L0 (sigma stripped), from Z_R(0)-Z_L(0) of check_boundary_ward.py.
True X0 is the circle |w|=Ra enclosing the whole collar, including xi(u); the centre value X(0) is NOT X0 here."""
from states import *
A=circle(.6,24); C0=circle(0,1)
# ---- parent cubic U=<D X0H mu>, two resolutions, two circle radii, lambda cut, pole at xi(u)
U=parent(upper_collar(20,20),circle(.6,40)); U2=parent(upper_collar(32,32),circle(.45,64))
Uc=parent(upper_collar(32,32),C0)
print('U  =<D X0H mu>, true circle :',U,U2,' -> U/4 =',U2/4)
assert abs(U-U2)<1e-8*abs(U2) and abs(U2.real)<1e-14
print('U with X at the centre       :',Uc,'  (|.|=D531 sec.6 number 1.72631e-7)')
assert abs(abs(Uc)-1.7263099964721396e-7)<1e-14 and Uc.imag*U2.imag<0
# residue at w_u: circle = centre + residue at w=lambda u, source by source
src=upper_collar(6,6); u=src[0]

P,t=RDT(1)/3,RDT(1)/6; f=lambda h:1+P*h/(1-t*h); df=lambda h:P/(1-t*h)**2
w0,st=H_tokens(f,df,src)
ph=np.exp(2j*np.pi*(np.arange(32)+.3)/32).astype(CDT)
# small circle about lambda*u (radius < distance to other sites is not needed: no other poles)
rad=abs(u)*RDT(.5); w=u+rad*ph[None,:]
res=complex(np.sum(w0*expand([('X',f(w),None),Dtok(None),st,MU])*(w-u)/w)/32)
lhs,rhs=parent(src,C0)+res,parent(src,circle(.6,40)); print("centre+residue, circle:",lhs,rhs); assert abs(lhs-rhs)<1e-7*abs(rhs)
print('circle - centre = residue at the xi(u) pole only: PASS')
# lambda structure: H integrand /lambda -> 0 (X0P0 b0K_v=0); hard+retained halves add for any cutoff
for cut in(.3,.7):
    a=parent(upper_collar(20,16,lo=0,hi=cut),A); b=parent(upper_collar(20,16,lo=cut,hi=1),A); assert abs(a+b-U2)<1e-7*abs(U2)
lo=[parent(upper_collar(16,6,lo=0,hi=h),A) for h in(.2,.1,.02)]
print('U restricted to lambda<h, h=.2,.1,.02:',[v.imag for v in lo]); assert abs(lo[1]/lo[0]-.25)<.02 and abs(lo[2]/lo[1]-.04)<.004
# ---- four contacts
src=upper_collar(10,10); u4=parent(src,A)/4; Z={}
D531.ALT=True
for word in(1,2):
    for part in'LR':
        v=[]
        for r in(1e-5,1e-7):
            phs=range(3) if part=='L' else np.exp(2j*np.pi*(np.arange(24)+.37)/24)
            v.append(contact0(src,r,part,word,phs,A))
        Z[word,part]=v[1]; print('word',word,part,'Z(r=1e-5,1e-7)=',v)
for k in((1,'L'),(2,'L'),(2,'R')): assert abs(Z[k]/u4-1)<1e-5
assert abs(Z[1,'R'])<1e-10*abs(u4)
# each single cyclic PCO point gives the same daughter
for word in(1,2):
    for p in range(3): assert abs(contact0(src,1e-8,'L',word,[p],A)/u4-1)<1e-5
print('Z_L1=Z_L2=Z_R2=U/4 (each cyclic PCO point separately on the left), Z_R1=0: PASS')
c=U2/4
print('b-less contact of +Q_B X0H:  word1 = Z_R-Z_L =',-c,'   word2 = 0  [R:',c,' L:',-c,']   word1-word2 =',-c)
# ---- leg daughters used for the partner
rng=np.random.default_rng(8); cz=lambda:CDT(complex(*rng.normal(size=2)))
a1,a2,b1,z,x=[cz() for _ in range(5)]
rest=[('Xi',a1,a2),('b',b1),('J',z)]; W=lambda q:[('c',q,'',None),('O',q)]
ref=expand([Dtok(None),W(x),rest,MU]); e=RDT(1e-6)
for v in(-1,.5,2):                       # Y at x+e, W at x, PCO at x+e*v
    for s in(1,-1):
        y=x+s*e; r=expand([('X',x+s*e*v,None),Dtok(None),Ytok(y,None),W(x),rest,MU])/ref; assert abs(r-.25)<1e-4
        ref0=expand([Dtok(None),W(x),rest,MU]); r=expand([('X',s*e*v,None),Dtok(None),Ytok(s*e,None),W(x),rest,MU])/ref0; assert abs(r-.25)<1e-4
print('[Y,W]->W/4 and [D,Y]->D/4 for every cubic PCO point and either side: PASS')
# ordinary retained Y/C pole of the J O bilocal: same coefficient in both words
zz,xx=CDT(.37+.21j),CDT(-.1); rr=RDT(1e-7); pol=[]
for word in(1,2): pol.append(complex(sum(rr*one_form(lambda f,df,vf:JO(f,df,vf,zz,xx),CDT(rr),'L',word,p,0) for p in range(3))/3))
ex=complex(1/(4*3*(zz-xx)*(1-zz/6)*(1-xx/6))); print('ordinary NS pole words 1,2, exact:',pol,ex)
assert all(abs(p/ex-1)<1e-5 for p in pol)
print('ALL PASS')
