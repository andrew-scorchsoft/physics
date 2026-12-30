"""Lehmann large ellipse for equal masses mu, lowest state coupling to one leg's current M: Abs M(s,t) partial waves converge for
-t < s-4mu^2+4(M^2-mu^2)^2/s. Pions (M=3mu, no cubic coupling) must give the textbook 28. With a cubic coupling M=2mu."""
import numpy as np
s=np.linspace(4,400,400001)
for M in(3,2): f=s-4+4*(M*M-1)**2/s; print("M=%d mu: every s>=4mu^2 fine for -t < %.3f mu^2 (worst s=%.2f)"%(M,f.min(),s[f.argmin()]))
