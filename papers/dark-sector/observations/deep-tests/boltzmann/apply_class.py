"""Patch CLASS v3.3.4's perturbation sector for the matched weak designer."""
from pathlib import Path
import shutil,sys
here=Path(__file__).resolve().parent
root=Path(sys.argv[1])
f=root/'source/perturbations.c'
s=f.read_text()
def replace(one,two):
    global s
    if s.count(one)!=1:raise ValueError(one[:95]+f' found {s.count(one)} times')
    s=s.replace(one,two)
replace('#include "parallel.h"','#include "parallel.h"\n#include "ward_designer.h"')
replace('  class_test((ppt->gauge == synchronous) && (pba->has_cdm == _FALSE_),','''  ward_setup(pba);
  class_test(ward_active && (ppt->gauge!=newtonian || pba->has_scf || pba->has_ncdm || pba->has_fld || pba->has_idm || pba->has_dcdm || pba->has_idr || pba->Omega0_k!=0. || !ppt->has_ad || ppt->has_bi || ppt->has_cdi || ppt->has_nid || ppt->has_niv || ward_f0<=0. || ward_f0>=1. || ward_x0<=0.),
             ppt->error_message,"Ward spectra require flat Newtonian-gauge radiation+baryons+reference CDM+Lambda and adiabatic modes.");
  class_test((ppt->gauge == synchronous) && (pba->has_cdm == _FALSE_),''')
for name in ['index_pt_phi_scf','index_pt_phi_prime_scf']:
    replace('class_define_index(ppv->'+name+',pba->has_scf,index_pt,1)',
            'class_define_index(ppv->'+name+',pba->has_scf || ward_active,index_pt,1)')
replace('''      if (pba->has_scf == _TRUE_) {

        ppv->y[ppv->index_pt_phi_scf]''','''      if (pba->has_scf == _TRUE_ || ward_active) {

        ppv->y[ppv->index_pt_phi_scf]''')
replace('''        ppw->pv->y[ppw->pv->index_pt_theta_cdm] = k*k*alpha;''','''        ppw->pv->y[ppw->pv->index_pt_theta_cdm] = k*k*alpha;
        if(ward_active){
          struct ward_bg w=ward_bg_at(pba,ppw->pvecback);
          if(getenv("WARD_IC_TRACE"))
            fprintf(stderr,"WARD_IC %.12e %.12e %.12e %.12e",k,a,a_prime_over_a,w.x);
          if(getenv("WARD_IC_TRACE")) fputc(10,stderr);
          ppw->pv->y[ppw->pv->index_pt_phi_scf]=w.xp*alpha;
          ppw->pv->y[ppw->pv->index_pt_phi_prime_scf]=a*a*w.xddot*alpha;
        }''')
replace('''    /* cdm contribution */
    if (pba->has_cdm == _TRUE_) {''','''    /* Canonical radial scalar + number-conserving mass-varying dust. */
    if (ward_active) {
      struct ward_bg w=ward_bg_at(pba,ppw->pvecback);
      const double q=y[ppw->pv->index_pt_phi_scf], P=y[ppw->pv->index_pt_phi_prime_scf];
      const double n=y[ppw->pv->index_pt_delta_cdm], t=y[ppw->pv->index_pt_theta_cdm];
      const double dr=w.rho*(n-q/w.x)/3.;
      const double kin=w.xp*P/a2;
      ppw->delta_rho += dr+(kin+w.Ux*q)/3.;
      ppw->delta_p += (kin-w.Ux*q)/3.;
      ppw->rho_plus_p_theta += (w.rho*t+k*k*w.xp*q/a2)/3.;
      ppw->rho_plus_p_tot += ppw->pvecback[pba->index_bg_rho_cdm];
      if(ppt->has_source_delta_m){ delta_rho_m+=dr; rho_m+=w.rho/3.; }
      if(ppt->has_source_delta_m || ppt->has_source_theta_m){
        rho_plus_p_theta_m+=w.rho*t/3.; rho_plus_p_m+=w.rho/3.;
      }
    } else if (pba->has_cdm == _TRUE_) {''')
replace('''        dy[pv->index_pt_theta_cdm] = - a_prime_over_a*y[pv->index_pt_theta_cdm] + metric_euler; /* cdm velocity */''','''        dy[pv->index_pt_theta_cdm] = - a_prime_over_a*y[pv->index_pt_theta_cdm] + metric_euler;
        if(ward_active) {
          struct ward_bg w=ward_bg_at(pba,pvecback);
          const double q=y[pv->index_pt_phi_scf],P=y[pv->index_pt_phi_prime_scf];
          const double psi=pvecmetric[ppw->index_mt_psi];
          dy[pv->index_pt_theta_cdm]+=(w.xp*y[pv->index_pt_theta_cdm]-k2*q)/w.x;
          dy[pv->index_pt_phi_scf]=P+w.xp*psi;
          dy[pv->index_pt_phi_prime_scf]=-2.*a_prime_over_a*P-(k2+a2*w.me2)*q
             +3.*w.xp*pvecmetric[ppw->index_mt_phi_prime]
             -a2*(w.Ux-w.rho/w.x)*psi+a2*w.rho*y[pv->index_pt_delta_cdm]/w.x;
        }''')
replace('  tau = tau_mid;\n\n  /** - find the number of intervals over which approximation scheme is constant */','  tau = tau_mid;\n  if(getenv("WARD_IC_ZMAX")){\n    double floor_tau;\n    class_call(background_tau_of_z(pba,atof(getenv("WARD_IC_ZMAX")),&floor_tau),pba->error_message,ppt->error_message);\n    if(tau<floor_tau) tau=floor_tau;\n  }\n\n  /** - find the number of intervals over which approximation scheme is constant */')
f.write_text(s)
shutil.copyfile(here/'ward_designer.h',root/'include/ward_designer.h')
