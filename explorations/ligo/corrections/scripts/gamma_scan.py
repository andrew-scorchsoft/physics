"""How the scalar Gauss-Bonnet delay bound depends on gamma = omega^2/V_max.
About 1 s. Writes results/gamma_scan.csv and results/event_verdicts.csv.

At high l the two channels have a 2x2 matrix  omega dT = [[g, -c], [-c, 0]]  relative to the GR scalar, where
 g = GR graviton minus GR scalar delay (falls as 1/omega), c = C(gamma) alpha omega GM (first-order mixing).
 fixed mixture: largest advance of any fixed packet relative to GR = c
 eigenchannel:  minus the lower eigenvalue = (sqrt(g^2+4c^2)-g)/2
"""
import csv, os
from sgb_delay import *
OUT=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','results')
def dGR(x,J,w=0): return -2*A0(x)*(J+1)*(2*(J-2)*x+3)/(x*x*((J-2)*x+3)**2)      # V_graviton - V_scalar
def consts(gam,l=1000):
    w,c=delay(V0,mix_eik,l,gam); _,g=delay(V0,dGR,l,gam)
    _,q=delay(V0,lambda x,J,w:dV0_paper(x,J,w,True),l,gam)
    w/=2; return -c/w, g*w, -q/w**3          # C, G (g=G/w), K (published advance = K alpha^2 w^3)
def eigen_adv(c,g): return (np.sqrt(g*g+4*c*c)-g)/2
def table():
    rows=[]
    for gam in (.5,.6,.7,.8,.9,.95,.99):
        C,G,K=consts(gam); f=(27/gam)**.5
        # advance at alpha=1/w^2: published K/w ; fixed mixture C/w ; eigenchannel lower eigenvalue with c=C/w, g=G/w  (all fall as 1/w)
        wpub=K; wfix=C; we=eigen_adv(C,G)
        rows.append((gam,C,G,K,1/wpub**2,1/wfix**2,1/we**2,f*wpub-.5,f*wfix-.5,27/gam,K/C))
    return rows
if __name__=='__main__':
    # against the referee's independent S-matrix run at l=100, gamma=0.9
    C,G,K=consts(.9); w=18.35
    for aJ,re,rf in ((1,-.0187,-.0709),(3,-.122,-.213),(10,-.592,-.707),(30,-1.980,-2.102)):
        c=C*aJ/10100*w; print('alpha J',aJ,'eigen %.4f (referee %.4f)  fixed %.4f (referee %.4f)'%(-eigen_adv(c,G/w),re,-c,rf))
    R=table(); h='gamma,published_formula_alpha,fixed_mixture_alpha,eigenchannel_alpha,l_published,l_fixed_mixture,alphaJ_at_crossing,published_over_fixed'.split(',')
    with open(os.path.join(OUT,'gamma_scan.csv'),'w',newline='') as fo:
        W=csv.writer(fo); W.writerow(h); print(h)
        for r in R:
            o=[r[0],'%.2g'%r[4],'%.2g'%r[5],'%.2g'%r[6],'%.0f'%r[7],'%.0f'%r[8],'%.0f'%r[9],'%.3g'%(r[4]/r[5])]; W.writerow(o); print(o)
