from ref_potential import *
# printed potential of 2612.12540 carries -lambda4 and -alpha2, so its -1 and +0.0075 enter here as +1 and -0.0075
# takes about four minutes
C={}
C['1907.07153 num. benchmark']=mk(l1=1,l2=.5,l3=3,l4=-.5,r1=1,r2=.5,r3=3,r4=-.5,a1=.5,a3=.5)
C['1907.07153 RGE benchmark']=mk(l1=.0625,r1=.01,r2=.0005,r3=.0226,a1=.01,a3=.64)
for n,(m2,m3,mpp) in enumerate([(8,.04,8),(8,.5,8),(8,1,8),(8,2,8),(10,2,10)],1):
    v=10.;r1=m3**2/(2*v*v)
    C[f'2012.13686 BP{n} (rho4=0)']=mk(l1=.13,r1=r1,r2=mpp**2/(2*v*v),r3=2*r1+2*m2**2/v**2,a3=2*(10/v)**2)
C['2612.12540 benchmark']=mk(l1=.124,l2=.75,l3=.4,l4=+1,r1=1.7e-5,r2=.75,a1=4.1e-4,a2=-7.5e-3,a3=4)
C['1401.3345v2 App settings']=mk(l1=.118,l2=.2,l3=-.234,r1=.003,r2=.001,r3=1.25,r4=.125,a1=.5,a2=.5,a3=.5)
for n,k in C.items():
    noL=n.startswith('2612')
    mask=np.ones(20)
    if noL:
        for i in (4,5,6,14,15,16): mask[i]=0
    b,x=minimise(k,mask=mask)
    P,L,Rr=fields(x)
    # with |x|=1 the sum of |field|^2 is 1/2, so sphere value = reduced/4
    red,arg=reduced(k,noL=noL)
    print(f'{n:32s} sphere min {4*b:+.6f}  orbit-space min {red/4:+.6f}  at (xi,w,e1,e2,p,c)={arg}')
