"""Apply Green matrices to canonical CDM+baryon post-recombination seeds."""
import csv
import json
import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq
from wave_growth import HERE, O_B, O_C, MREF, history, hu, propagate

def main():
    inp=np.loadtxt(HERE/'reference-z99-seeds.csv',delimiter=',',skiprows=1)
    inter=PchipInterpolator(np.log(inp[:,0]),inp[:,1:],axis=0)
    def evaluate(k,coupled,hot):
        k=np.atleast_1d(k)
        x=inter(np.log(k)).T
        op=O_C*(history(5.9)['fr'] if coupled else 1)
        def density(m):
            mat=propagate(99,5.9,k,m,coupled,seed='basis',hot=hot)
            out=np.einsum('ijk,jk->ik',mat,x[:4])
            return (O_B*out[0]+op*out[2])/(O_B+op)
        warm,cold=density(MREF),density(np.inf)
        return (warm/cold)**2,cold/x[-1]
    k=np.unique(np.r_[np.geomspace(.5,400,66),1,5,hu(MREF),100,200])
    report=[]
    with (HERE/'physical-seed-shape.csv').open('w') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(['k_Mpcinv','coupled','thermal','wave_to_cold_P','cold_amplitude_over_canonical_CAMB_final'])
        for coupled in [True,False]:
            for hot in [False,True]:
                power,ratio=evaluate(k,coupled,hot)
                w.writerows(zip(k,[coupled]*len(k),[hot]*len(k),power,ratio))
                khalf=brentq(lambda v:evaluate(v,coupled,hot)[0][0]-.5,170,230)
                xhalf=brentq(lambda x:(np.cos(x**3)/(1+x**8))**2-.5,0,1)
                # Illustrative seed is canonical Hu's fitted amplitude multiplied into all
                # four initial CDM transfer components, an explicit alternative homogeneous IC.
                def hu_mult(v):
                    x=xhalf*v/hu(MREF)
                    return (np.cos(x**3)/(1+x**8))**2
                kh_loaded=brentq(lambda v:hu_mult(v)*evaluate(v,coupled,hot)[0][0]-.5,30,40)
                report.append(dict(coupled=coupled,thermal=hot,conditional_half_Mpcinv=khalf,
                     preloaded_Hu_half_Mpcinv=kh_loaded,
                     at_Hu_half_conditional_P=float(power[k==hu(MREF)][0]),
                     cold_amplitude_over_CAMB_final_k1=float(ratio[k==1][0]),
                     cold_amplitude_over_CAMB_final_k100=float(ratio[k==100][0])))
    (HERE/'physical-seed-checks.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2))

if __name__=='__main__':
    main()
