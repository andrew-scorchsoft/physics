"""Local, instantaneous radial scalar-force test at the Sagittarius remnant."""
import json
from pathlib import Path
import numpy as np

# ICRS -> Galactic orthogonal direction-cosine matrix (Hipparcos convention).
E2G=np.array([[-.0548755604162154,-.8734370902348850,-.4838350155487132],
              [ .4941094278755837,-.4448296299600112, .7469822444972189],
              [-.8676661490190047,-.1980763734312015, .4559837761750669]])
kpc=3.085677581491367e19
R0=8.178
# Eilers et al. Table 1; v_c=209.6 at 18.74 kpc is a fixed potential scale.
VC=209.60

def triad(ra,dec):
    la,be=np.deg2rad([ra,dec])
    return (np.array([np.cos(la)*np.cos(be),np.sin(la)*np.cos(be),np.sin(be)]),
            np.array([-np.sin(la),np.cos(la),0]),
            np.array([-np.cos(la)*np.sin(be),-np.sin(la)*np.sin(be),np.cos(be)]))

def calculate(dmod,mu_ra,mu_dec,vlos,H0):
    # Table C3, Montanari et al.; velocities km/s, distance in kpc.
    D=10**((dmod-10)/5)
    sky,ra,dec=triad(283.8313,-30.4606)
    l=E2G@sky
    pos=D[...,None]*l-np.array([R0,0,0])
    inward=-pos/np.linalg.norm(pos,axis=-1,keepdims=True)
    sol=369.82*triad(264.021,48.253)[0]
    # Add Solar-system CMB motion; remove local Hubble velocity difference.
    helio=(vlos-H0/1000*D)[...,None]*sky+4.740470464*D[...,None]*(mu_ra[...,None]*ra+mu_dec[...,None]*dec)
    u=helio@E2G.T+sol
    return np.linalg.norm(pos,axis=-1),np.linalg.norm(u,axis=-1),np.sum(inward*u,axis=-1)

def main():
    rng=np.random.default_rng(1234)
    param=[(17.13,.11),(-2.736,.044),(-1.357,.043),(140.,2.)]
    central=[np.asarray(c) for c,err in param]
    samples=[rng.normal(c,err,60000) for c,err in param]
    records={}
    for label,alpha,d,h0 in [('strong1.2',.3649750911,-.279997534,70),
                         ('strong1.8',.195001886,-.2242590066,70),
                         ('weak64',2/64**2,.00044077895022103555,67.4)]:
        R,v,vin=calculate(*central,h0)
        rs,vs,vis=calculate(*samples,h0)
        H=h0*1000/(1000*kpc)
        grav=(VC*1000)**2/(R*kpc)
        radi=-H*d*vin*1000
        total=H*abs(d)*v*1000
        q=lambda v: np.quantile(v,[.16,.5,.84]).tolist()
        records[label]=dict(R_kpc=R,speed_CMB_kms=v,inward_kms=vin,
                inward_kms_16_50_84=q(vis), radius_kpc_16_50_84=q(rs),
                metric_scale_m_s2=grav,alpha=alpha,dlnm_dN=d,
                drift_inward_m_s2=radi,max_drift_m_s2=total,
                radial_drift_over_gradient_at_half_dark=radi/(.5*alpha*grav),
                full_drift_over_gradient_at_half_dark=total/(.5*alpha*grav),
                dark_fraction_at_equal_full_drift=total/(alpha*grav))
    assert np.allclose(E2G@E2G.T,np.eye(3),atol=1e-12)
    (Path(__file__).parent/'sgr_vector.json').write_text(json.dumps(records,indent=2)+'\n')

if __name__=='__main__':
    main()
