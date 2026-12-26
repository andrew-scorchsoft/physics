import numpy as np;from core2 import *
# n=2 STU, p equal charges, r_h=1
def go(p,Q,N=6000,l0=-9.):
    # b=1/(r^{1-p/4}(r+Q)^{p/4}); parametrise by y=log r
    y=np.linspace(9.5,0,N); r=np.exp(y); s=Q/(r+Q)
    # log R=y+ (p/4) log(1+Q/r); dlogR/dy=1-(p/4) s ; q=dR/dr
    l=-(y+(p/4)*np.log1p(Q/r)); j=1-(p/4)*s     # dl/dy=-j
    # log q = log(R/r)+log j ; dlogq/dy=(j-1)+ j'/j, s'=-s(1-s)
    js=(p/4)*s*(1-s); u=-((j-1)+js/j)/j        # dlogq/dl=-(..)/j
    uy=lambda F,h=1e-5:(F(y+h)-F(y-h))/(2*h)
    def U(y):
        r=np.exp(y);s=Q/(r+Q);j=1-(p/4)*s;return -((j-1)+(p/4)*s*(1-s)/j)/j
    up=-uy(U)/j
    # x=m/(r^3 H), R_=dx/dl ; C=R_ q/b^3
    lc=lambda y:(lambda r,s,j: np.log((3-p*s))-3*y-p*np.log1p(Q/r)-np.log(j) + np.log(j)+(p/4)*np.log1p(Q/r) +3*(y+(p/4)*np.log1p(Q/r)))(np.exp(y),Q/(np.exp(y)+Q),1-(p/4)*Q/(np.exp(y)+Q))
    # D=-dC/dl
    C=np.exp(lc(y)); 
    # C=(3-p s) exactly up to const:  D = -dC/dl = C_y/j, C_y = p s(1-s)
    D=p*s*(1-s)/j
    lq=(p/4)*np.log1p(Q/r)+np.log(j)
    lK=lambda y:(lambda s,r:np.log(p*s*(1-s)/(1-(p/4)*s))+((p/4)*np.log1p(Q/r)+np.log(1-(p/4)*s))+(y+(p/4)*np.log1p(Q/r)))(Q/(np.exp(y)+Q),np.exp(y))
    kap=-uy(lK)/j
    sh=Q/(1+Q);a=p*sh/(3*(3-p*sh))
    z=analyse(l,u,up,lK(y),kap,a,2)
    print(p,Q,'neg',z['neg'],'ratio %.6f exact %.6f'%(z['ratio'],4/3*(3-p*sh)/(4-p*sh)),'bound %.4f'%np.exp(-2*a/(1-a)),end=' ')
    # exact: h=3(1+Y^2)^{p/4}, Y^2=Q; Fstar (C units)=(2/3)Y^2h''/h*C0/C_h
    Y=np.sqrt(Q);h=3*(1+Q)**(p/4);h1=3*(p/2)*Y*(1+Q)**(p/4-1);h2=3*(p/2)*(1+Q)**(p/4-1)+3*(p/2)*(p/4-1)*2*Q*(1+Q)**(p/4-2)
    H=3/(3-p*sh);print('F* %.6f exact %.6f  det %.6f exact %.6f'%(z['F'],(2/3)*Q*h2/h*H,z['det'],(2/3)*(Q/h**2)*(h*h2-h1**2/3)*H))
for p,Q in [(1,.5),(1,1.4),(1,1.6),(1,2.2),(2,1.),(3,2.)]:
    for N in (3000,12000): go(p,Q,N)
