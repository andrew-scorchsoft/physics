"""Evaluate ACT-only DR6 40<=L<=763 lens reconstruction at externally chosen spectra."""
from pathlib import Path
import argparse
import json
import numpy as np

TYPES=('tt','ee','bb','te')
INDEX={'tt':1,'ee':2,'bb':4,'te':3}

def from_class(path):
    with path.open() as f:
        header=''.join(f.readline() for _ in range(11))
    native='total lensed [l(l+1)/2pi]' in header and '6:phiphi' in header
    export=header.startswith('# CLASS native dimensionless D_l, columns ell TT EE TE BB phiphi')
    if not (native or export):
        raise ValueError('Use CLASS, dimensionless, native lensed spectra with potential column')
    data=np.loadtxt(path)
    ell=data[:2998,0]
    if not np.array_equal(ell,np.arange(2,3000)):raise ValueError('need lensed spectra through 2999')
    pref=ell*(ell+1)
    out={key:np.r_[0.,0.,data[:2998,i]*2*np.pi/pref*(2.7255e6)**2] for key,i in INDEX.items()}
    out['kk']=np.r_[0.,0.,data[:2998,5]*np.pi*pref/2]
    return out


def calc(spectra,d):
    keys=('kk',*TYPES)
    b=d['w']@spectra['kk']
    delta={k:spectra[k]-d['fid_'+k] for k in keys}
    corr_n1=sum(d['N1_'+k]@delta[k] for k in keys)
    corr_norm=sum(d['norm_'+k]@delta[k] for k in TYPES)
    result={}
    for mode,cov,pred in [('cmb_corrected','cov',b+corr_n1+corr_norm),('lens_only','cov_marg',b)]:
        precision=np.linalg.inv(d[cov])*(796-len(b)-2)/(796-1)
        resid=d['y']-pred
        sig=1/np.sqrt(pred@precision@pred)
        amp=float(pred@precision@d['y']*sig**2)
        result[mode]=dict(chi2=float(resid@precision@resid),model_bandpowers=pred.tolist(),
                          fitted_overall_amplitude=amp,amplitude_error=float(sig),
                          amplitude_profile_chi2=float((d['y']-amp*pred)@precision@(d['y']-amp*pred)))
    return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('response',type=Path);p.add_argument('output',type=Path)
    p.add_argument('model',nargs='+',help='label=path to native CLASS lensed C_l; fid uses archive theory')
    p.add_argument('--scales',nargs=2,type=Path,metavar=('REF_LINEAR','REF_NONLINEAR'),
                   help='transfer a common reference nonlinear correction as a sensitivity test')
    a=p.parse_args();d=dict(np.load(a.response))
    out=dict(centres=(d['w']@np.arange(3000)).tolist(),measured=d['y'].tolist(),
             covariance_diagonal_sigma=np.sqrt(np.diag(d['cov'])).tolist(),projection_residual=float(d['projection_error']))
    for m in a.model:
        k,sep,path=m.partition('=')
        theory={key:d['fid_'+key].copy() for key in ('kk',*TYPES)} if m=='fid' else from_class(Path(path))
        if a.scales and m!='fid':
            linear,nonlin=map(from_class,a.scales)
            # Transfer the smooth nonlinear lensing-power ratio. For the CMB-response
            # correction use the additive shift (TE has zero crossings).
            theory['kk'][2:]*=nonlin['kk'][2:]/linear['kk'][2:]
            for key in TYPES:theory[key]+=nonlin[key]-linear[key]
        out[k]=calc(theory,d)
    if 'reference' in out and 'weak' in out:
        pairs={}
        for mode,ckey in [('cmb_corrected','cov'),('lens_only','cov_marg')]:
            ref=np.asarray(out['reference'][mode]['model_bandpowers'])
            weak=np.asarray(out['weak'][mode]['model_bandpowers'])
            weight=np.linalg.inv(d[ckey])*(796-len(ref)-2)/(796-1)
            diff=weak-ref
            pairs[mode]=dict(delta_chi2=out['weak'][mode]['chi2']-out['reference'][mode]['chi2'],
                             squared_model_distance=float(diff@weight@diff))
        out['model_comparison']=pairs
    a.output.write_text(json.dumps(out,indent=2)+'\n')
    for k,v in out.items():
        if isinstance(v,dict) and k!="model_comparison":
            print(k,*[(m,round(t['chi2'],3),round(t['fitted_overall_amplitude'],4),round(t['amplitude_error'],4)) for m,t in v.items()])
