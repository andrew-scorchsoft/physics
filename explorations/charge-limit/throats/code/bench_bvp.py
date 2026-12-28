from cont import *
S=seed(8.,1.02,.25,.36,.75,.95)
for L,n,w,a in ((1e8,24,.7,.1),(1e12,24,.7,.1),(1e12,30,.5,.1),(1e14,28,.6,.06),(1e12,20,.4,.2)):
    s=newgrid(8.,.7,L=L,n=n,w=w,a=a);k=s.solve(S.interp(s),S.q,S.nu,'q',8*1.02,tol=1e-12,maxit=12);i=k.info();print('L=%.0e n=%d w=%.1f a=%.2f r=%.13f phi0=%.13f qB0=%.13f nu=%.11f con=%.0e N=%d'%(L,n,w,a,i['r'],i['phi0'],i['u']*8,i['nu'],i['con'],k.N))
