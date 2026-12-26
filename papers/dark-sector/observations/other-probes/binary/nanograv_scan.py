"""Sensitivity of fitted binary period derivatives in the NANOGrav 15-year v2.1.0 release."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import tarfile

import numpy as np
from binary_test import orbit, ROOT, RHO_GEV_CM3

ARCHIVE_MD5='557d42dd8486a5f8272d90dec9b228a8'
ARCHIVE_URL='https://zenodo.org/records/16051178/files/NANOGrav15yr_PulsarTiming_v2.1.0.tar.gz?download=1'


def select(archive, band):
    digest=hashlib.md5()
    with archive.open('rb') as reader:
        for block in iter(lambda:reader.read(8*1024*1024),b''):
            digest.update(block)
    if digest.hexdigest()!=ARCHIVE_MD5:raise ValueError('Expected NANOGrav-15y pulsar timing v2.1.0')
    files={}
    with tarfile.open(archive,'r|gz') as src:
        for member in src:
            if member.isfile() and member.name.endswith('.par') and f'/{band}/par/' in member.name:
                files[member.name]=src.extractfile(member).read().decode()
    if not files:raise ValueError('No timing parameter files found')
    return files


def read_model(contents):
    fields={}
    for line in contents.splitlines():
        words=line.split()
        if words and words[0] in ['PSR','PSRJ','BINARY','PBDOT','PB','ECC','E','EPS1','EPS2','START','FINISH','FB0']:
            fields[words[0]]=words[1:]
    return fields


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('archive',type=Path)
    ap.add_argument('--band',choices=['wideband','narrowband'],default='wideband')
    args=ap.parse_args()
    prefix='ng15' if args.band=='wideband' else 'ng15-narrowband'
    files=select(args.archive,args.band)
    skipped={};rows=[];counter=0
    for path,content in sorted(files.items()):
        model=read_model(content)
        name=(model.get('PSR') or model.get('PSRJ'))[0]
        if 'BINARY' not in model:
            skipped.setdefault('isolated',[]).append(name);continue
        counter+=1
        if 'PB' not in model:
            skipped.setdefault('no_explicit_PB',[]).append(name);continue
        if 'PBDOT' not in model or len(model['PBDOT'])<3 or model['PBDOT'][1]!='1':
            skipped.setdefault('no_fitted_PBDOT_with_error',[]).append(name);continue
        ecc=model.get('ECC') or model.get('E')
        if ecc:
            e=float(ecc[0])
        elif 'EPS1' in model and 'EPS2' in model:
            e=np.hypot(float(model['EPS1'][0]),float(model['EPS2'][0]))
        else:
            skipped.setdefault('no_eccentricity',[]).append(name);continue
        p=float(model['PB'][0])
        # PINT writes dimensionless TT PBDOT and uncertainty, both in s/s.
        value=float(model['PBDOT'][0]);err=float(model['PBDOT'][2])
        if not 0<err<1e-7:raise ValueError((name,value,err))
        for n in range(1,5):
            m,signal,_=orbit(p,e,n)
            rows.append([name,path,model['BINARY'][0],p,e,value,err,n,m,signal,signal/err])
    columns=['PSR','archive_member','binary_model','Pb_day','ecc','observed_Pbdot','formal_Pbdot_error',
             'N','resonant_m_eV','maximal_abs_metric_Pbdot','signal_over_formal_error']
    with (ROOT/(prefix+'-resonances.csv')).open('w') as f:
        w=csv.writer(f,lineterminator='\n');w.writerow(columns);w.writerows(rows)
    best=sorted(rows,key=lambda x:-x[-1])[0]
    stats=dict(archive_md5=ARCHIVE_MD5,archive_url=ARCHIVE_URL,band=args.band,parameter_files=len(files),
               explicit_binary_models=counter,selected_parameter_files=len(rows)//4,
               selected_unique_pulsars=len(set(x[0] for x in rows)),skipped=skipped,
               density_GeV_cm3=RHO_GEV_CM3,best_sensitivity_to_resonance_optimised_individually=dict(zip(columns,best)),
               optimal_density_for_signal_equal_1sigma_GeV_cm3=RHO_GEV_CM3/best[-1])
    print(json.dumps(stats,indent=2))
    (ROOT/(prefix+'-scan.json')).write_text(json.dumps(stats,indent=2)+'\n')
if __name__=='__main__':main()
