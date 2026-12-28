"""Tests of wide.py: energies of known data, E conserved vs mass, order of convergence, moving data."""
from wide import *
import time,json
R=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','runs','')
# 1. Energy: compare with independent bubble A of bubble_kick (its E is 2x ours): A=5,a=.6,C=5 -> -2.518 ; dent .1 -> -2.276
pA=dict(q0=5.,w0=.6,bumps=[(3.,.6,0.)])
d=Data(pA,grid());print('bubble A: 2E=%.4f (report -2.518)'%(2*d.E))
print('   run:',evolve(d,1.))
# 2. convergence of a time-symmetric bouncing bubble and of a moving one
for name,p in(('judge best',dict(q0=-.15,w0=1.249,bumps=[(.533,.124,8.343*.124*I),(1.41,.731,-.267*.731*I),(3.233,1.114,0)])),
              ('moving',json.load(open(R+'moving_1.json'))['best'][0]['bubble']),('massive',json.load(open(R+'mass_1.json'))['best'][0]['bubble'])):
    r=[]
    for N in(350,700,1400,2800):
        t=time.time();d=Data(p,grid(N));
        if not d.ok: print(name,'no data');break
        o=evolve(d,2.);r.append(o['rmin']);print(name,N,'E=%.5f rmin=%.8f taumin=%.4f con=%.1e max(M-E)=%.2e bounced=%s trapped=%s %.1fs'%(d.E,o['rmin'],o['taumin'],o['con'],o['Mmax'],o['bounced'],o['trapped'],time.time()-t))
    if len(r)==4: print('   order from rmin:',np.round(np.log2(abs((r[0]-r[1])/(r[1]-r[2]))),2),np.round(np.log2(abs((r[1]-r[2])/(r[2]-r[3]))),2))
