"""D263 blind solver: limits. Inputs quoted in X-BLIND.md. mu-1 = -(alpha_H+3 beta_1)."""
import numpy as np
st,sy=1e-3,2e-3; m,s=1e-3,np.hypot(st,sy)
print('LARES 2: mu-1 = %.4f +- %.4f (quadrature); 95%%: [%.4f, %.4f]'%(m,s,m-1.96*s,m+1.96*s))
print('   signal-only alpha_1 equivalent 8(mu-1): +-%.3f (1 sigma)'%(8*s))
print('Hulse-Taylor (Dima-Vernizzi, 2 sigma): [-0.0075, 0.0025]')
x,e=0.999963-1,63e-6
print('Double pulsar: %.1e +- %.1e; 95%% half-width %.1e; LARES2/dpsr = %.0f'%(x,e,1.96*e,s/e))
a,ea=-0.7e-4,1.8e-4                      # LLR, 95%
print('aligned case alpha_H=-beta_1: beta_1 = %.1e +- %.1e, mu-1 = %.1e +- %.1e (95%%)'%(-a/16,ea/16,a/8,ea/8))
# size of the dipole acceleration at the Moon per unit K, uniform v
GM,r,v=3.986e14,3.844e8,370e3
acc=v*np.sqrt(2*GM)*r**-1.5; ref=0.5*2.5e-4*v*1.02e3/9e16*GM/r**2
print('Moon: dipole %.2g K m/s^2; alpha_1=2.5e-4 polarising accel ~%.1g m/s^2; K ~ %.0e (order of magnitude)'%(acc,ref,ref/acc))
