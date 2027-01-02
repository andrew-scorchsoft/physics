"""Extend a2 engine by D3 vector multiplet sources: C (c3, odd, gh1), p (phi_AB), q (psi_aA).  F is a2's F."""
import sys; sys.path.insert(0,__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'..','..','blind'))
from alg import *
for A,B in PAIRS: reg(f'p{A}{B}',0,2,0,0,0,add4(e4(A,-1),e4(B,-1)),'p')
for a in (0,1):
  for A in range(4): reg(f'q{a}{A}',1,3,0,0,H[a],e4(A,-1),'q')
reg('C',1,0,1,0,0,Z4,'C')
import basis
basis.GR+=['p','q','C']
