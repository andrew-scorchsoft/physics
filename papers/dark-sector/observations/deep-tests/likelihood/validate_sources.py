#!/usr/bin/env python3
"""Compare independent low-ell terms to Cobaya's published native likelihood functions."""
import argparse
import ast
import hashlib
import io
import json
from pathlib import Path
from urllib.request import urlopen
from zipfile import ZipFile
from types import SimpleNamespace
import numpy as np
from scipy.interpolate import InterpolatedUnivariateSpline
import os
from cmb_likelihood import Planck


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('work',type=Path);args=p.parse_args();root=Path(__file__).resolve().parent
    # Only the two published native routines are read. Downloaded files can also be
    # validated by inspecting the translation and evaluating the same public tables.
    sha='b76b6fed2a6c8c5594c6f92d5058bef10079746a'
    refs={};l=Planck();dl=l.v['reference_Dl'];x=np.vstack([np.zeros((2,3)),dl]);refs['source_revision']=sha
    for n,ch,our in [('TT',0,1),('EE',2,2)]:
        url=f'https://raw.githubusercontent.com/CobayaSampler/cobaya/{sha}/cobaya/likelihoods/planck_2018_lowl/{n}.py'; z=ast.parse(urlopen(url,timeout=25).read().decode());clazz=next(t for t in z.body if isinstance(t,ast.ClassDef)); methods={t.name:t for t in clazz.body if isinstance(t,ast.FunctionDef)}
        # Instantiate just their initialisation and log-likelihood as ordinary isolated functions.
        space=dict(np=np,os=os,InterpolatedUnivariateSpline=InterpolatedUnivariateSpline)
        for nm in ('initialize','log_likelihood'):
            f=methods[nm];f.decorator_list=[];exec(compile(ast.Module(body=[f],type_ignores=[]),'native_'+n,'exec'),space)
        out=args.work/n;out.mkdir(exist_ok=True,parents=True);archive=root/'data'/('planck_2018_low'+('T' if n=='TT' else 'E')+'.zip')
        with ZipFile(archive) as h:
            for k in h.namelist(): (out/Path(k).name).write_bytes(h.read(k))
        obj=SimpleNamespace(get_install_options=lambda:True,packages_path=str(out),get_path=lambda _:str(out),lmin=2,lmax=29,_lmin=2,_lmax=29,_stepEE=.0001,_table_file_name='prob_table.txt')
        obj.log_likelihood=lambda *a:space['log_likelihood'](obj,*a);space['initialize'](obj)
        expected=-2*obj.log_likelihood(x[:,ch]);calc=l.costs(l.compress(dl))[our];refs[n]={'published_minus2loglike':float(expected),'independent':float(calc),'difference':float(calc-expected)}
        if abs(expected-calc)>1e-7:raise RuntimeError('low-ell check failed for '+n)
    refs['high_logL']=l.test_loglike
    refs['published_high_TT_logL']=-101.58123068722583
    refs['high_TT_logL']=-.5*l.channel_chi2(l.compress(dl))[0]
    if abs(refs['high_TT_logL']-refs['published_high_TT_logL'])>1e-7:
        raise RuntimeError('published marginal TT check failed')
    (root/'validation.json').write_text(json.dumps(refs,indent=2)+'\n');print(refs)


if __name__=='__main__':main()
