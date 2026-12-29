"""Sizes for m=1e-14 kg, closest approach 200 um, t=2 s. Splitting 250 um, centres 450 um apart (collinear), so nearest arms 200 um."""
import numpy as np
G,hb,c=6.67430e-11,1.054571817e-34,2.99792458e8
m,d,t=1e-14,2e-4,2.; L,s=4.5e-4,2.5e-4; mP=np.sqrt(hb*c/G)
base=G*m*m*t/(hb*d); geo=d*(2/L-1/(L+s)-1/(L-s)); phi=base*geo
print("G m^2 t/(hbar d) =",base,"= (m/mP)^2 (ct/d): (m/mP)^2=",(m/mP)**2," ct/d=",c*t/d)
print("entangling phase phi=",phi," C=|sin(phi/2)|=",abs(np.sin(phi/2))," D=|phi|/4=",abs(phi)/4)
v=s/t; k=m*v/hb
print("Gm/(c^2 d) (relative [X_A^platform,p_B]/i hbar) =",G*m/c**2/d)
dl=G*m/c**2*k*s/d; print("Weyl phase: kick k=m*s/t/hbar=",k," displacement s of B:",dl," ratio to phi",dl/abs(phi))
print("with d/c-duration kick, v->c upper limit:",G*m*m/(hb*c)*s/d)
P2=lambda D:G*m*m*t/hb
print("max |phi| from the direct term before light crosses, t=d/c:",G*m*m/(hb*c)*abs(geo)," crossing time",d/c)
print("mass for G m^2/(hbar c)=1:",mP)
print("integrated Coulomb-dressing failure, |phase of [U_A(flip),W_B(t)]| =",abs(phi)/2*1," (=2D; between ZZ eigenphases, equals phi/2)")
print("free-fall displacement 0.5 g t^2:",.5*G*m/d**2*t*t," m")
print("minimum D implied by observed C=0.05,0.125:",[.5*np.arcsin(x) for x in (.05,.125)])
