"""Canonical linear CDM spectrum and finite-difference transfer seeds (CAMB 2.0.5)."""
from pathlib import Path
import camb
import numpy as np

HERE=Path(__file__).resolve().parent
def main():
    h=.674
    pars=camb.set_params(H0=100*h,ombh2=.049*h*h,omch2=.265/.999*h*h,omk=0,
                         mnu=0,num_massive_neutrinos=0,nnu=3.044,tau=.054,
                         As=2.1e-9,ns=.965,TCMB=2.7255)
    pars.WantCls=False
    eps=.002
    zm,zp=100*np.exp([eps,-eps])-1   # earlier and later N
    pars.set_matter_power(redshifts=[zm,99.,zp,5.9], kmax=450., k_per_logint=8)
    data=camb.get_results(pars)
    def spectrum(v1=None,v2=None):
        return data.get_matter_power_interpolator(nonlinear=False,var1=v1,var2=v2,
                        hubble_units=False,k_hunit=False,silent=True)
    pk=spectrum()
    k=np.geomspace(1e-4,210,1501)
    np.savetxt(HERE/'reference-z5p9.csv',np.c_[k,pk.P(5.9,k)],delimiter=',',
               header='k_Mpcinv,Pk_Mpc3',comments='',fmt='%.12g')
    k=np.geomspace(.5,425,401)
    pc=spectrum('delta_cdm','delta_cdm')
    pb=spectrum('delta_baryon','delta_baryon')
    pbc=spectrum('delta_baryon','delta_cdm')
    assert (pbc.P(99,k)>0).all()
    dc=np.sqrt(pc.P(99,k)); db=np.sqrt(pb.P(99,k))
    def derivative(p):
        return (np.sqrt(p.P(zp,k))-np.sqrt(p.P(zm,k)))/(2*eps*dc)
    columns=np.c_[k,db/dc,derivative(pb),np.ones_like(k),derivative(pc),np.sqrt(pk.P(5.9,k))/dc]
    np.savetxt(HERE/'reference-z99-seeds.csv',columns,delimiter=',',
        header='k_Mpcinv,db_over_dc0,d_db_dln_a_over_dc0,dc_over_dc0,d_dc_dln_a_over_dc0,dmtot_z5p9_over_dc0',
        comments='',fmt='%.12g')
    print('CAMB',camb.__version__,'z99 seeds at maximum k',columns[-1])

if __name__=='__main__':
    main()
