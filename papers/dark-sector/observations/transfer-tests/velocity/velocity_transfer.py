"""Growing-mode force/mass-drift decomposition and Grimm et al. (2025) checks.

Offline. Requires Python 3, NumPy, SciPy, and adjacent grimm_* input files.
"""
import json
from pathlib import Path
import numpy as np
from numpy.polynomial.polynomial import polyval, polyder
from scipy.integrate import solve_ivp, quad
from scipy.linalg import block_diag

ROOT=Path(__file__).resolve().parent
OB,OC,OM=.05,.25,.30
NI=np.log(.25)
MPC_METRES=3.0856775814913673e22


def H(a,omega=OM):
    return np.sqrt(omega/a**3+1-omega)


def hlog(a,omega):
    return -1.5*(omega/a**3)/H(a,omega)**2


def growth(model,phase_seed=1.,rate_scale=1.):
    a=np.exp(NI)
    integ=quad(lambda t:(t*H(t))**-3,0,a,epsabs=1e-14)[0]
    g=rate_scale*(hlog(a,OM)+1/(a*a*H(a)**3*integ))
    def rhs(n,y):
        x,db,vb,dc,vc=y
        h,d,S,F,dx=terms(n,y,model)
        return [dx,vb,S-(2+h)*vb,vc,S+F-(2+h+d)*vc]
    r=solve_ivp(rhs,(NI,0),[model or 1,1,g,phase_seed,g*phase_seed],
                method='DOP853',rtol=8e-12,atol=2e-13,dense_output=True)
    assert r.success
    return r.sol


def terms(n,y,model):
    a=np.exp(n)
    x,db,vb,dc,vc=y
    W=1/(a**3*H(a)**2)
    S=1.5*W*(OB*db+OC*dc/x)
    dx=np.sqrt(3*OC*W*(1-1/x)) if model else 0*x
    F=3*OC*W*dc/x**3 if model else 0*x
    return hlog(a,OM),-dx/x,S,F,dx


def predict(bg,model,z,tracer):
    n=-np.log1p(np.asarray(z))
    y=bg(n)
    x,db,vb,dc,vc=y
    h,d,S,F,dx=terms(n,y,model)
    if tracer=='free_baryon':
        q=np.zeros_like(x)
    elif tracer=='free_phase':
        q=np.ones_like(x)
    else:
        q=OC/(OC+OB*x)
    U=(1-q)*vb+q*vc
    return {'velocity':U,'weyl':2*S/3,'S':S,'h':h,'q':q,'x':x,'d':d,
            'gradient':q*F/S,'drift':-q*d*U/S,'total':q*(F-d*U)/S,
            'free_gradient':F/S,'common_velocity_to_gradient':
                np.divide(-d*U,F,out=np.zeros_like(x),where=F!=0)}


def score(obs,pred,C):
    d=obs-pred
    return float(d@np.linalg.solve(C,d))


def profile(obs,pred,C):
    w=np.linalg.solve(C,pred)
    A=float(obs@w/(pred@w))
    return {'amplitude':A,'chi2':score(obs,A*pred,C)}


def spline_projection(zdata,C,samples,zout):
    """Four not-a-knot cubic knots equal one global cubic, as in Grimm et al."""
    design=np.polynomial.polynomial.polyvander(zdata,3)
    w=np.linalg.solve(C,design)
    coeff=np.linalg.solve(design.T@w,w.T@samples)
    return polyval(zout,coeff),polyval(zout,polyder(coeff))


def main():
    j=json.loads((ROOT/'grimm_inputs.json').read_text())
    z,raw,rsd_err=[np.array(j[key]) for key in ('z_data','fhat_data','fhat_data_errors')]
    zs=np.array(j['maglim_zeff'])
    C=block_diag(np.diag(rsd_err[:-7]**2),j['covariance_wiggle'],j['covariance_SDSS'])
    J=np.array(j['Jhat_maglim'])
    CJ=np.array(j['Jhat_covariance'])
    Gcov=np.loadtxt(ROOT/'grimm_cov.csv',delimiter=',')
    G=np.array([float(line.split()[1])-1 for line in (ROOT/'grimm_figure2.txt').read_text().splitlines()
                if line and not line.startswith('#') and len(line.split())==3])
    fig_sigma=np.array([float(line.split()[2]) for line in (ROOT/'grimm_figure2.txt').read_text().splitlines()
                        if line and not line.startswith('#') and len(line.split())==3])
    alternative_cov=Gcov*np.outer(fig_sigma/np.sqrt(np.diag(Gcov)),fig_sigma/np.sqrt(np.diag(Gcov)))
    w0=np.linalg.solve(Gcov,np.ones(4))
    output={'gamma_means':G.tolist(),'zero_response_chi2':score(G,0.,Gcov),
            'constant_gamma':[w0@G/w0.sum(),1/np.sqrt(w0.sum())], 'models':{}}
    fit,df=spline_projection(z,C,raw,zs)
    hf=hlog(1/(1+zs),.3111)
    Greco=2/3*((2+hf)*fit-(1+zs)*df)/J-1
    output['measured_spline_check_Gamma']=Greco.tolist()
    assert np.max(abs(Greco-G))<.015
    for model in (0,1.2,1.8):
        bg=growth(model); out={}
        for tracer in ('free_baryon','inherited_halo','free_phase'):
            pp=predict(bg,model,zs,tracer)
            pfull=predict(bg,model,z,tracer)
            U=pfull['velocity']; S=pp['S']
            gphysical=pp['total']
            gfid=gphysical+(hf-pp['h'])*pp['velocity']/S
            us,du=spline_projection(z,C,U,zs)
            gspline=((2+hf)*us-(1+zs)*du)/S-1
            # Confirm physical derivative independently of analytic force splitting.
            ep=2.e-5
            zzp=(1+zs)*np.exp(-ep)-1
            zzm=(1+zs)*np.exp(ep)-1
            vp=predict(bg,model,zzp,tracer)['velocity']
            vm=predict(bg,model,zzm,tracer)['velocity']
            gd=((vp-vm)/(2*ep)+(2+pp['h'])*pp['velocity'])/S-1
            assert max(abs(gd-gphysical))<2e-8
            rawfits={}
            for mask_label,mask in [('all',np.ones(len(z),dtype=bool)),('z_ge_0.05',z>=.05)]:
                y=np.r_[raw[mask],J]; u=np.r_[U[mask],pp['weyl']]
                cov=block_diag(C[np.ix_(mask,mask)],CJ)
                rawfits[mask_label]=profile(y,u,cov)
                rsd_only=profile(raw[mask],U[mask],C[np.ix_(mask,mask)])
                weyl_only=profile(J,pp['weyl'],CJ)
                rawfits[mask_label]['separate_normalisations']={
                    'RSD':rsd_only,'Weyl':weyl_only,'combined_chi2':rsd_only['chi2']+weyl_only['chi2']}

            row={'gamma_exact':gphysical.tolist(),'gamma_hfid':gfid.tolist(),
                'gamma_spline_hfid':gspline.tolist(), 'chi2_Gamma_exact':score(G,gphysical,Gcov),
                'chi2_Gamma_hfid':score(G,gfid,Gcov),'chi2_Gamma_spline_hfid':score(G,gspline,Gcov),
                'chi2_spline_cov_with_released_sigma':score(G,gspline,alternative_cov),
                'finite_difference_error':float(max(abs(gd-gphysical))),
                'profiled_primary_data':rawfits}
            if model:
                sens=[]
                for ds in (.8,1.,1.2):
                    for vs in (.7,1.,1.3):
                        b=growth(model,ds,vs);p=predict(b,model,zs,tracer)
                        sens.append(score(G,p['total'],Gcov))
                row['physical_chi2_seed_range']=[min(sens),max(sens)]
            out[tracer]=row
        zlocal=np.array([0.,.02,.05,.1,.295,.467,.626,.771])
        phase=predict(bg,model,zlocal,'free_phase')
        halo=predict(bg,model,zlocal,'inherited_halo')
        out['transfer']={'z':zlocal.tolist(),'x':phase['x'].tolist(),
            'phase_pair_boost':(2/phase['x']**2*np.sign(model)).tolist(),
            **{k:phase[k].tolist() for k in ('d','free_gradient','drift','total')},
            'halo_drift_to_gradient_in_differential_acceleration':
                halo['common_velocity_to_gradient'].tolist(),
            'halo_bulk_anomaly':halo['total'].tolist()}
        if model:
            d=abs(phase['d'][0]); alpha=2/phase['x'][0]**2
            H0_si=70*1000/MPC_METRES
            out['example_today']={'drift_accel_300kms_m_s2':H0_si*d*300000,
                'unit_dark_Newtonian_field_m_s2':1e-12,
                'antiparallel_speed_to_cancel_km_s':alpha*1e-12/(H0_si*d)/1000}
        output['models'][str(model)]=out
    (ROOT/'velocity_results.json').write_text(json.dumps(output,indent=2)+'\n')


if __name__=='__main__':
    main()
