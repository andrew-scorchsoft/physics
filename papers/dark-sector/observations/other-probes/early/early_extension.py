#!/usr/bin/env python3
"""Two C²-identical-match continuations of the weak polar branch at z=3."""
import csv
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.constants import G, c, electron_volt, h as planck, k as boltzmann, m_e, m_p, physical_constants
from scipy.integrate import cumulative_trapezoid, quad, solve_ivp
from scipy.optimize import brentq

import model

OUT = Path(__file__).resolve().parent
H0 = 67.4e3/3.085677581491367e22  # s^-1
DH = model.C_OVER_H  # Mpc
E0_EV = H0 * physical_constants['reduced Planck constant in eV s'][0]
MASS_EV = 1e-20
T0 = 2.7255
HBAR = 0.674
OGAMMA = 2.4728e-5/HBAR**2 * (T0/2.7255)**4
YHE = .245
NH0 = (1-YHE)*model.O_B * (3*H0**2/(8*np.pi*G))/m_p
SIGMA_T = physical_constants['Thomson cross section'][0]
YJ, YC = np.log(4.),np.log1p(10000.)


def run_ode(f,span,ic,method="DOP853",rtol=2e-12,atol=2e-14,**kwargs):
    result=solve_ivp(f,span,ic,method=method,rtol=rtol,atol=atol,dense_output=True,**kwargs)
    if not result.success: raise RuntimeError(result.message)
    return result.sol


class Branches:
    def __init__(self,join_z=3.,max_step=.05,check_physical=True):
        self.yjoin=np.log1p(join_z)
        self.s = model.trajectory(-YC-0.02,0.01)
        self.atjoin = self.designer(self.yjoin)
        st = self.atjoin
        self.xj,self.uj,self.slope,self.curv = st["x"],st["U"],st["Ux"],st["Uxx"]
        self.umin = self.uj-self.slope**2/(2*self.curv)
        assert self.curv>0 and self.umin>0
        # a³ p is regular during kinetic domination. No reference H is used in this integration.
        def eqs(y,ic):
            x,P=ic
            E,d,v,_,Ux=self.quad_values(y,x,P)
            return [-v/E,np.exp(-3*y)*(Ux-d/x)/E]
        self.sol=run_ode(eqs,(self.yjoin,YC),[self.xj,st["p"]*np.exp(-3*self.yjoin)],max_step=max_step) if self.yjoin < YC else None
        # Equivalent formulation integrating x and physical p directly tests canonical-momentum conditioning.
        def physical(y,ic):
            x,v=ic
            E,d,_,_,Ux=self.quad_values(y,x,v*np.exp(-3*y))
            return [-v/E,3*v+(Ux-d/x)/E]
        self.physical=run_ode(physical,(self.yjoin,YC),[self.xj,st["p"]],max_step=.8*max_step) if check_physical and self.yjoin < YC else None
    def designer(self,y):
        return model.values(-y,self.s(-y))
    def quad_values(self,y,x,P):
        ai=np.exp(y); v=P*ai**3
        d=3*model.O_P*ai**3*model.X0/x
        dx=x-self.xj
        U=self.uj+self.slope*dx+.5*self.curv*dx**2
        E=np.sqrt((3*model.O_B*ai**3+3*model.O_R*ai**4+d+U+.5*v*v)/3)
        return E,d,v,U,self.slope+self.curv*dx
    def E(self,y):
        if y<=self.yjoin:return model.totals(-y)[0]
        x,P=self.sol(y)
        return self.quad_values(y,x,P)[0]


def horizon_bound(branch,z,rad_factor=1.):
    # No cold-phase or quadratic-ODE extrapolation above z_cut. H>=H_cut by
    # total NEC and >=H0*rad_factor*sqrt(O_R)/a² by a positive radiation floor.
    y=np.log1p(z)
    Ecut=branch.E(YC); ac=np.exp(-YC)
    rad=rad_factor*np.sqrt(model.O_R)
    ax=np.sqrt(rad/Ecut)
    assert 0<ax<ac and 0<y<YC
    early=DH*(2/np.sqrt(rad*Ecut)-1/(ac*Ecut))
    finite=DH*quad(lambda t: np.exp(t)/branch.E(t),y,YC,points=[branch.yjoin] if y<branch.yjoin<YC else [],epsabs=1e-11)[0]
    dist=DH*quad(lambda t:np.exp(t)/branch.E(t),0,y,points=[branch.yjoin] if y>branch.yjoin else [],epsabs=1e-11)[0]
    return (finite+early)/dist,early


def h_visibility(E,fudge=1.14,yst=np.log1p(1800.)):
    # Hydrogen effective three-level model. Helium electrons added separately as an optical-depth bound.
    def rates(y,ic):
        z1=np.exp(y); T=T0*z1; t4=T/1e4
        nh=NH0*z1**3
        alpha=fudge*4.309e-19*t4**-.6166/(1+.6703*t4**.5300)
        beta=alpha*(2*np.pi*m_e*boltzmann*T/planck**2)**1.5*np.exp(-3.39957*electron_volt/(boltzmann*T))
        H=H0*E(y); K=(121.567e-9)**3/(8*np.pi*H)
        x=ic[0]; neutral=nh*(1-x)
        C=(1+K*8.22458*neutral)/(1+K*(8.22458+beta)*neutral)
        return [C/H*(nh*alpha*x*x-beta*np.exp(-10.1988*electron_volt/(boltzmann*T))*(1-x))]
    temp=T0*np.exp(yst)
    ratio=(2*np.pi*m_e*boltzmann*temp/planck**2)**1.5*np.exp(-13.59837*electron_volt/(boltzmann*temp))/(NH0*np.exp(3*yst))
    initial=2/(1+np.sqrt(1+4/ratio))
    y=np.linspace(np.log1p(20),np.log1p(6000),6001)
    sol=run_ode(rates,(yst,y[0]),[initial],method="Radau",rtol=2e-9,atol=1e-12)
    # Above the Saha start use a fully ionised H plasma. Suppressed helium corrections to
    # this idealisation do not change optical depth between z=20 and 500.
    xe=np.ones(len(y)); used=y<=yst; xe[used]=sol(y[used])[0]
    evec=np.array([E(t) for t in y])
    gamma=NH0*SIGMA_T*c/H0*np.exp(3*y)*xe
    tau=cumulative_trapezoid(gamma/evec,y,initial=0)
    geta=gamma*np.exp(-y-tau)
    return dict(z_at_Hydrogen_tau1_from_z20=float(np.expm1(np.interp(1,tau,y))),
                z_at_largest_sampled_conformal_visibility=float(np.expm1(y[np.argmax(geta)])),
                visibility_peaks_at_grid_boundary=bool(np.argmax(geta)==len(y)-1),
                transmission_from_z500_to20=float(np.exp(-np.interp(np.log1p(500),y,tau))),
                transmission_from_z200_to20=float(np.exp(-np.interp(np.log1p(200),y,tau))))


def main():
    branch=Branches()
    equality=(model.O_B+model.O_C)/model.O_R-1
    def particleeq(y):
        return model.O_B+model.O_C*branch.designer(y)["fr"]-model.O_R*np.exp(y)
    trueeq=np.expm1(brentq(particleeq,np.log1p(1000),np.log1p(10000)))
    rows=[]
    mass_in_H0=MASS_EV/E0_EV
    for z in (3,20,50,100,500,1089,equality,10000):
        y=np.log1p(z); exact=branch.designer(y); x,P=branch.sol(y)
        E,d,v,U,Ux=branch.quad_values(y,x,P); Eref=exact['h']
        rows.append([z,exact['fr'],exact['mass'],mass_in_H0*exact['mass']/Eref,
                     E/Eref,v*v/(6*E**2),mass_in_H0*model.X0/(x*E),x])
    with (OUT/"early-history.csv").open("w") as f:
        out=csv.writer(f,lineterminator="\n")
        out.writerow(["z","exact_fraction_reference_cold_dust","exact_phase_mass_over_today","exact_angular_m_over_H",
                      "quadratic_H_over_reference","quadratic_kinetic_fraction","quadratic_angular_m_over_H","quadratic_chi_over_M"])
        out.writerows(rows)
    grid=np.linspace(YJ,YC,1001)
    x,P=branch.sol(grid); x2,v2=branch.physical(grid)
    es=branch.quad_values(grid,x,P)[0]; es2=branch.quad_values(grid,x2,v2*np.exp(-3*grid))[0]
    err=float(np.max(abs(es2/es-1)))
    if err>3e-8:raise ArithmeticError("Independent evolution failed")
    reference=h_visibility(lambda y:model.totals(-y)[0])
    rec=h_visibility(branch.E)
    assert abs(reference['z_at_largest_sampled_conformal_visibility']-1090)<5
    # Yp sensitivity: even assuming every helium atom stays doubly ionised through z=500.
    hemax=(YHE/2)*(3*H0**2/(8*np.pi*G))*model.O_B/m_p*SIGMA_T*c/H0
    hetau=hemax*quad(lambda y: np.exp(3*y)/branch.E(y),np.log1p(20),np.log1p(500))[0]
    bounds={}
    for z in (200,500,1089):
        b,tail=horizon_bound(branch,z);half,_=horizon_bound(branch,z,.5)
        bounds[f"at_or_before_z{z}"]={"max_100theta_lightspeed":100*b,
                    "max_100theta_half_radiation_Hfloor":100*half,"early_light_tail_max_Mpc":tail}
    # Sound horizon integral purely for the exact-reference branch's thermodynamic control.
    zstar=reference['z_at_largest_sampled_conformal_visibility']; astar=1/(1+zstar)
    ref_sound=DH*quad(lambda a:1/np.sqrt(3*(1+3*model.O_B*a/(4*OGAMMA))*
                              (model.O_R+(model.O_B+model.O_C)*a+model.O_L*a**4)),0,astar)[0]
    ref_dist=DH*quad(lambda y:np.exp(y)/model.totals(-y)[0],0,np.log1p(zstar))[0]
    spectrum=OUT/"data"/"COM_PowerSpect_CMB-TT-binned_R3.01.txt"
    source_hash=hashlib.sha256(spectrum.read_bytes()).hexdigest()
    if source_hash!="ed2b8b51b033e668e661f6cf4eb7705f15bcaf358189dfc4a4481cc7020130cd":
        raise ValueError("Unexpected Planck TT release")
    ell,dell=np.loadtxt(spectrum,usecols=(0,1),unpack=True)
    peak_bins=[]
    for left,right in ((150,300),(450,625),(730,900)):
        inside=(ell>=left)&(ell<=right)
        peak_bins.append(float(ell[inside][np.argmax(dell[inside])]))
    data=dict(Planck_TT_input_sha256=source_hash,Planck_TT_peak_bin_centres=peak_bins,
              Planck_TT_successive_bin_peak_spacings=np.diff(peak_bins).tolist(),z_match=3,match_U_Uprime_Usecond=[branch.uj,branch.slope,branch.curv],
              quadratic_global_U_min=branch.umin,max_relative_H_formulation_difference=err,
              original_designer_z_total_effective_dust_equals_radiation=equality,
              original_designer_z_particle_phase_plus_baryons_equals_radiation=trueeq,
              conventional_recombination_reference=reference,quadratic_recombination_diagnostic=rec,
              conservative_z500_transmission_with_all_helium_double_ionised=float(rec['transmission_from_z500_to20']*np.exp(-hetau)),
              three_level_hydrogen_sensitivity_F1=h_visibility(branch.E,1.0),
              three_level_hydrogen_sensitivity_start_z2000=h_visibility(branch.E,1.14,np.log1p(2000)),
              c_light_horizon_upper_bounds=bounds,
              exact_reference_rough_hydrogen_control_100theta=float(100*ref_sound/ref_dist),
              model_baryon_physical_density=model.O_B*HBAR**2,model_baryon_offset_LUNA_sigma=(model.O_B*HBAR**2-.02233)/.00036)
    (OUT/"early-checks.json").write_text(json.dumps(data,indent=2)+"\n")
    print(json.dumps(data,indent=2))

if __name__=="__main__":main()
