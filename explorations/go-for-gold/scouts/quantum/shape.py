"""Geometric factor for two bodies coupled by gravity: K=|d2V/dx1dx2|, Lambda=K/(G rho sqrt(mA mB)).
Lambda = 4 pi <a|P|b> with P=kx^2/k^2, a,b normalised indicator functions. 2D bodies (long in z), FFT with padding.
Also G_geo = <a|P|a>/|<a|P|b>| (the factor in arXiv:2611.38148; DP-type noise can entangle if < sqrt 2)."""
import numpy as np
def run(mA,mB,dx,pad=4):
    n0,n1=mA.shape; N1=pad*n1; N0=max(pad*n0,N1)  # the box must be as tall as the slab is wide
    a=mA/np.sqrt((mA**2).sum()); b=mB/np.sqrt((mB**2).sum())
    A=np.fft.rfft2(a,(N0,N1)); B=np.fft.rfft2(b,(N0,N1))
    kx=np.fft.fftfreq(N0)[:,None]; ky=np.fft.rfftfreq(N1)[None,:]
    # lattice laplacian symbol keeps P a projector-like multiplier in [0,1]
    sx=np.sin(np.pi*kx)**2; sy=np.sin(np.pi*ky)**2
    P=sx/np.where(sx+sy==0,1,sx+sy)
    w=np.full((1,N1//2+1),2.); w[0,0]=1; 
    if N1%2==0: w[0,-1]=1
    f=lambda X,Y: (w*P*(X.conj()*Y).real).sum()/(N0*N1)
    return f(A,A),f(B,B),f(A,B)
def combs(t,L,p,fill):
    """slab thickness t (x), width L (y), period p, each body fills fraction fill/2 of a period"""
    y=np.arange(L); ph=(y%p)/p
    A=(ph<fill/2); B=(ph>=0.5)&(ph<0.5+fill/2)
    return np.repeat(A[None,:],t,0).astype(float),np.repeat(B[None,:],t,0).astype(float)
if __name__=="__main__":
    # check: two long square bars side by side, plane separated along x
    s=64; m=np.zeros((2*s,s)); A=m.copy();A[:s]=1; B=m.copy();B[s:]=1
    aa,bb,ab=run(A,B,1,16); print("touching square bars Lambda=%.3f G_geo=%.3f"%(4*np.pi*abs(ab),aa/abs(ab)))
    for t,L,p,fill in [(64,512,64,1),(64,1024,32,1),(64,1024,16,1),(64,2048,16,1),(32,2048,16,1),
                       (64,1024,32,.75),(64,2048,16,.75),(64,1024,32,.5),(64,2048,16,.5)]:
        A,B=combs(t,L,p,fill); aa,bb,ab=run(A,B,1,4)
        print("comb L/t=%4.0f p/t=%.4f fill=%.2f  Lambda=%6.3f (cap %.3f)  G_geo=%.3f"%(L/t,p/t,fill,4*np.pi*abs(ab),2*np.pi,aa/abs(ab)))
