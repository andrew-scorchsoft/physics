"""Test W4: scatter from web to web of the field at y, relative to the true field, for a source spread evenly over the past back to
redshift z, and for its most distant eighth. usage: scatter.py files"""
import sys,numpy as np,analyse as A
from math import sqrt,pi
print('%-24s %5s | %s'%('web','runs','scatter of links, G4 and ratio: whole past | far eighth'))
for f in sys.argv[1:]:
    fs=f.split(','); d,H=A.load(fs); rho=float(d['rho']); N0=int(d['N0']); tr,_=A.truth(d,8); c=sqrt(rho/6)/2/pi/rho; r=A.rules(H,N0,(1,2)); n=len(H)
    o=[(c*r[k].sum(1)/tr.sum()).std(ddof=1) for k in('links','G4')]+[(c*r[k][:,7]/tr[7]).std(ddof=1) for k in('links','G4')]
    print('%-5s %-4s rho %.3g N0 %d %5d | %.4f %.4f ratio %.1f | %.4f %.4f ratio %.1f  (each scatter +-%.0f%%)'%(d['model'],d['x'],rho,N0,n,o[0],o[1],o[1]/o[0],o[2],o[3],o[3]/o[2],100/sqrt(2*n)))
