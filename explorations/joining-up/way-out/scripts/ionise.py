"""Does the slow-sound glow ionise hydrogen too fast?  Our own check of the whole-paper referee.  See PROOF.md, the correction under the sound-cone table."""
import sys,io,contextlib
sys.path.insert(0,'.')
with contextlib.redirect_stdout(io.StringIO()):
    import glow_limit as gl
import numpy as np
def spec(am,cs,E,nn=8):
    a=am/gl.hbc; top=1/a; W=np.geomspace(min(top*1e-3*cs,1),top*1e7,1500); s_=np.linspace(-30,0,900)
    s=(W**2)[:,None]*np.exp(s_)
    h=((1-1j*a*np.sqrt(W[:,None]**2*(cs**-2-1)+s))*(1-1j*a*np.sqrt(s)))**-nn
    I=np.cumsum(s*s*(abs(h)+h.imag),1)*(s_[1]-s_[0])
    def j(e):
        o=W>e*(1+1e-9); x=np.log(4*e*(W[o]-e)/s[o,-1]); i=np.clip(((x-s_[0])/(s_[1]-s_[0])).astype(int),0,len(s_)-1)
        return gl.G/(4*np.pi**3)*np.trapezoid(np.where(x>s_[0],I[o,i],0),W[o])
    return np.array([gl.flux(j,e) for e in E])
E=np.geomspace(13.6,1000,60); sig=6.3e-18*(13.6/E)**3
for am,cs in ((.65e-9,.1),(1e-9,.1),(1.2e-9,.1),(1.5e-9,.1)):
    f=spec(am,cs,E); print(am,cs,'Gamma_H = %.2e /s'%(4*np.pi*np.trapezoid(f*sig,E)),' worst glow/budget over 13.6 eV-1 keV %.2g'%max(f/[gl.budget(e) for e in E]))
E2=np.geomspace(1,1e5,30); f=spec(1.5e-9,.1,E2); print('1.5nm worst over 1 eV-100 keV',max(f/[gl.budget(e) for e in E2]))
