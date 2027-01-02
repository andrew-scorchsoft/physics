"""Stokes value of the sewn cell per word: -(seam) -(left neck) +(right neck); common overall sign not fixed here.
Usage: cell_sum.py WORD n nt"""
import sys
import cell_boundary as cb, cell_necks as cn
w,n,nt=map(int,sys.argv[1:4]); r0=1/36
s=cb.seam(w,n,nt); L=cn.neck('L',w,n,n+4,1e-3*r0); L2=cn.neck('L',w,n,n+4,5e-4*r0); R=cn.neck('R',w,n,n+4,1e-5*r0)
L=[2*b-a for a,b in zip(L,L2)]
out={}
for k,i in (('fill',0),('collar',1)): out[k]=(-s[k]-L[i]+R[i]).imag; print('word',w,n,nt,k,'seam %.11f left %.11f right %.11f cell %.11f pole %.11f'%(s[k].imag,L[i].imag,R[i].imag,out[k],s['pole_'+k].imag))
print('word',w,n,nt,'TOTAL cell %.11f i'%sum(out.values()))
KX={1:-0.000328538733,2:-0.007215975952}[w]
print('   implied vertical+b-less part = cell + L4[X0K] = %.3e i; fill check %.3e'%(sum(out.values())+KX,0))
