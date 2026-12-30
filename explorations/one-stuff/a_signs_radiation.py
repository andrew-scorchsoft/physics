"""Extra waves from a positive medium. One-exchange residue R = Einstein + alpha T_ij T_ij + beta T_ii^2, all poles at c.
Static positivity (settled sources T00 and T_ij = tau(delta-kk)) needs alpha+2 beta>=1. Compare with binary pulsars.
Leading order in v/c; T_ij = I_ij''/2 with the usual conserved total source. A few seconds."""
import numpy as np
def orbit(e,n=4000):
    E=(np.arange(n)+.5)*2*np.pi/n; w=(1-e*np.cos(E))/n                 # G=M=mu=a=1, time weight
    r=1-e*np.cos(E); x=np.array([np.cos(E)-e,np.sqrt(1-e*e)*np.sin(E),0*E]); v=np.array([-np.sin(E),np.sqrt(1-e*e)*np.cos(E),0*E])/r
    a=-x/r**3; j=-v/r**3+3*x*(x*v).sum(0)/r**5
    o=lambda p,q:np.einsum('it,jt->ijt',p,q)
    return o(j,x)+3*o(a,v)+3*o(v,a)+o(x,j),w
c,wc=np.polynomial.legendre.leggauss(8); ph=np.arange(16)*2*np.pi/16
N=np.array([[np.sqrt(1-u*u)*np.cos(p),np.sqrt(1-u*u)*np.sin(p),u] for u in c for p in ph]); WN=np.repeat(wc/2/16,16)
def power(e):
    T,w=orbit(e); S=(T**2).sum((0,1)); tr=np.trace(T); gr=0
    for n,wn in zip(N,WN):
        q=np.einsum('i,ijt->jt',n,T); z=n@q; gr=gr+wn*(z**2-2*(q**2).sum(0)+S-.5*(z-tr)**2)
    return (gr*w).sum(),(S*w).sum(),(tr**2*w).sum()
for name,e,lim in(("circular",0,None),("Double Pulsar",.0878,1.3e-4),("Hulse-Taylor",.617,None)):
    g,S,t=power(e); f=(1+73/24*e**2+37/96*e**4)/(1-e*e)**3.5
    print(f"{name:14s} e={e:.4f} Einstein/Peters={g/(12.8*f):.9f}  extra/Einstein = {S/g:.5f} alpha + {t/g:.6f} beta;"
          f" three photons+scalar (1,1): total {1+S/g+t/g:.4f}; least trace-only (0,1/2): +{t/g/2:.2e}, formula {5/64*e*e*(1+e*e/4)/((1-e*e)**3.5*f):.2e}")
gd,Sd,td=power(.0878); gh,Sh,th=power(.617)
b=1/(2-td/Sd); al=1-2*b   # double pulsar extra tuned to zero on the edge alpha+2beta=1
print(f"tune the Double Pulsar to zero extra on the edge: alpha={al:.2e}, beta={b:.5f}; Hulse-Taylor extra = {(al*Sh+b*th)/gh:.4f}")
