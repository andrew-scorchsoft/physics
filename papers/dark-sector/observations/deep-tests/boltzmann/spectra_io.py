"""Convert CLASS native dimensionless D_ell columns to stated covariance units."""
from pathlib import Path
import sys
import numpy as np

def export(source,dest,tcmb=2.7255):
    a=np.loadtxt(source)
    ell=a[:,0]
    l2=ell*(ell+1)
    phi=a[:,5]*2*np.pi/l2
    columns=np.column_stack((ell,a[:,1]*(tcmb*1e6)**2,a[:,3]*(tcmb*1e6)**2,
                            a[:,2]*(tcmb*1e6)**2,phi,.25*l2**2*phi))
    np.savetxt(dest,columns,delimiter=',',header='ell,TT,TE,EE,Cl_phiphi,Cl_kappakappa',
               comments='',fmt=['%d']+['%.12e']*5)

if __name__=='__main__':export(*sys.argv[1:])
