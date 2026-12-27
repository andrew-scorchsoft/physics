"""Relative likelihood of GW170817's binary deformability, saved as a small table (posterior / prior, from explorations/ligo/tidal/scripts/gw170817.py's method).
usage: python3 gwlike.py folder"""
import sys,os,csv,numpy as np
D=sys.argv[1]; Z=.0099; H=os.path.dirname(os.path.abspath(__file__))
lt=lambda m1,m2,l1,l2:16/13*((m1+12*m2)*m1**4*l1+(m2+12*m1)*m2**4*l2)/(m1+m2)**5
X=np.arange(0,1601,10.); out=[X]
for n in ('low','high'):
    a=np.genfromtxt(f'{D}/{n}_spin_PhenomPNRT_posterior_samples.dat.gz',names=True); m1,m2,l1,l2=(a[k] for k in('m1_detector_frame_Msun','m2_detector_frame_Msun','lambda1','lambda2')); L=lt(m1,m2,l1,l2)
    r=np.random.default_rng(0); p=lt(m1.repeat(60),m2.repeat(60),r.uniform(0,5000,60*len(m1)),r.uniform(0,5000,60*len(m1))); e=np.arange(0,2001,100.); h=np.histogram(p,e)[0]/len(p)/100; c=(e[1:]+e[:-1])/2
    w=1/(L*np.interp(L,c,h/c)); k=np.exp(-.5*((X[:,None]-L)/30)**2)@w+np.exp(-.5*((X[:,None]+L)/30)**2)@w; k/=k.max(); out.append(k); print(n,'peak',X[k.argmax()],'at 400,540,700:',np.round(np.interp([400,540,700],X,k),3))
np.savetxt(os.path.join(H,'../gw170817_likelihood.csv'),np.array(out).T,delimiter=',',fmt='%.5g',header='binary_deformability,low_spin,high_spin',comments='')
