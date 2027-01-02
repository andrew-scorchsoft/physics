"""Leading cubics, the charge-covariance test, and the two rows, all from literal operator strings.
Every vertex carries eps=+1 with the orientation of engine.orient; check_factorisation.py shows that this IS the
factorisation-fixed phase (s=+1 for all p1,p2).  Expansion of the string field: MSV (4.x) 'eopen':
field coefficient +, antifield coefficient (-1)^{phi_+ + 1}, with <phi_-|phi_+>=1."""
from rowdefs import *
m.mp.dps=90
M=m.mpf; C=m.mpc
for n,r,p in (('ws',1,1),('wbs',1,1),('c',2,1),('mb',3,1),('g',0,0),('cs',4,0),('mbs',0,0),('w1',5,0),('w',6,0),('wb',7,0)): gen(n,r,p)
# string-field components (odd for open, even for closed)
A_c=lambda x,v:times(g_('c'),VY(x,v,'Y'))
A_cs=lambda x,v,L=():times(g_('cs',+1),D(x,v,L))                 # V_D odd  -> +
A_w=lambda x,v,t='W',n='w':times(g_(n),VW(x,v,t))
A_wb=lambda x,v,t='N':times(g_('wb'),VW(x,v,t))
A_ws=lambda x,v,t='S',L=():times(g_('ws',-1),Ws(x,v,t,L))               # V even -> -
A_wbs=lambda x,v,t='S':times(g_('wbs',-1),Ws(x,v,t))
A_mb=lambda x,v:times(g_('mb'),VMu(x,v,'m'))
A_mbs=lambda x,v:times(g_('mbs',+1),VMus(x,v,'ms'))              # V odd -> +
A_g=lambda z,v:times(g_('g'),Lam(z,m.conj(z),v,[m.conj(C(w)) for w in v]))
p0=C('.37','1.9'); z0=[M(0)]*4
def get(r,*names):
    k=tuple(sorted(names,key=lambda n:GEN[n][0])); return r.get(k,0)
def cubic(ops,MM,*names):
    xs=[M(-1),M(0),M('1.3')]
    return get(correlator([o(x,[]) for o,x in zip(ops,xs)]+[PCO(p0,[],1)],MM),*names)*sgn(orient([],xs,[]))
# ---- leading cubics, S = sum (coefficient)(monomial in the stated order)
a_w =cubic([lambda x,v:A_c(x,v),lambda x,v:A_w(x,v),lambda x,v:A_ws(x,v)],two('W','S'),'ws','c','w')         # word Y W W*
a_wb=cubic([A_wb,A_c,A_wbs],two('N','S'),'wbs','c','wb')                                                       # word Wbar Y Wbar*
a_mb=cubic([A_mb,A_c,A_mbs],two('m','ms',1),'mbs','c','mb')                                                    # word mu Y mu*
def beta_density(th,word='mS'):
    r,n=M(0),M(10)**12; z=r+m.expj(th); dz=C(0,1)*z   # Wbar* far away: the frame of the face
    r1=correlator([A_g(z,[dz]),A_mb(r,[0]),A_wbs(n,[0]),PCO(p0,[0],1)],JMO('m','S'))
    return get(r1,'g','wbs','mb','dt0')*sgn(orient([z],[r,n],[([dz],[M(0),M(0)])]))
TH=m.mpf('1.1'); b_A=beta_density(TH); assert abs(beta_density(M('2.3'))-b_A)<1e-9   # density i/4 dtheta is constant, so pointwise = integrated
print('cubics:  w* c w :',m.nstr(a_w,8),'  wbar* c wbar :',m.nstr(a_wb,8),'  mubar* c mubar :',m.nstr(a_mb,8),'  wbar* g mubar, density in dtheta (one Lambda frame):',m.nstr(b_A,8))
if __name__=='__main__':
    # ---- TEST 1 (leading order, no input from the rows): gauge covariance of wbar* g mubar
    # BV (bv.py, check_bv.py) requires a_mb=-a_wb and a_w=-a_wb
    assert abs(a_mb+a_wb)<1e-12 and abs(a_w+a_wb)<1e-12; print('TEST 1a: a(mubar*)=-a(wbar*), a(w*)=-a(wbar*) PASS')
    # the same as two faces of the literal disk <Lambda; mu,Y,Wbar*>: each face vs product, and their sum
    dl=M(10)**-10; r,y,n=M('-.6'),M('.5'),M('1.9'); pp=C('.1','2.3')
    def face4(at,th):
        x={'mu':r,'W*':n}[at]; z=x+dl*m.expj(th); dz=C(0,1)*(z-x)
        f=get(correlator([A_g(z,[dz]),A_mb(r,[0]),A_c(y,[0]),A_wbs(n,[0]),PCO(x+dl*C('.3','2'),[0],1),PCO(pp,[0],2)],JMO('m','S')),'g','c','wbs','mb','dt0')
        out=(-(z-x),[M(0)]*3); return f*sgn(orient([z],[r,y,n],[([out[0]],out[1]),([dz],[M(0)]*3)]))   # outward normal first
    f1=m.quad(lambda t:face4('mu',t),[0,m.pi],maxdegree=4); f2=m.quad(lambda t:face4('W*',t),[0,m.pi],maxdegree=4)
    print('TEST 1b: faces {L,mu|Y,W*},{L,W*|mu,Y} =',m.nstr(f1,10),m.nstr(f2,10),' sum',m.nstr(f1+f2,3)); assert abs(f1+f2)<1e-9*abs(f1) and abs(f1)>1e-3
    # product prediction from -(1/2)(S,S): first face = -d_R S/d wbar  d_L S/d wbar*  etc. magnitude check
    print('         |face|/|a*b| =',m.nstr(abs(f1/(a_wb*b_A*m.pi)),10))
    # ---- ROWS.  chain = [0,1]_t x (boundary of M), dt0=t (PCOs only), then M1 modulus, then M2 modulus.
    dl=M(10)**-10
    def PV(pa,va,k): return PCO(pa,va,k)
    def lower(word,pt):
        """U density: string fields (c*,c,w,wbar) in the given cyclic word, 2-form dt0 dt1, orientation [0,1]xM2"""
        xs,vx,Ls,(p2,p3),(v2,v3),(h2,h3)=pt
        mk=dict(D=lambda x,v:A_cs(x,v,[0,Ls]),Y=A_c,W=A_w,N=A_wb)
        r=correlator([mk[o](x,[0,v]) for o,x,v in zip(word,xs,vx)]+[PV(p2,[v2,h2],1),PV(p3,[v3,h3],2)],two('W','N'))
        return get(r,'cs','c','w','wb','dt0','dt1')*sgn(orient([],xs,[([],vx)]))
    def rowX(word,pt,pc):
        """node D replaced by the collapsing pair (W1,W*)"""
        xs,vx,Ls,(p2,p3),(v2,v3),(h2,h3)=pt; X=[];V=[];O=[];out=[];tags=[]
        for o,x,v in zip(word,xs,vx):
            if o=='D':
                # pair at x and x+dl ; its scale, and with it the local coordinate of the off-shell W*, runs with velocity Ls
                O+=[lambda x,v:A_w(x,v,'W1','w1'),lambda x,v:A_ws(x,v,'S',[0,Ls])]; X+=[x,x+dl]; V+=[v,v+dl*Ls]; out+=[M(0),-dl]; P1=x+dl*pc; VP1=v+dl*pc*Ls
            else: O+=[dict(Y=A_c,W=A_w,N=A_wb)[o]]; X+=[x]; V+=[v]; out+=[M(0)]
        def f(p): # e^{-phi} pairs: -1 each, plus twist contractions W1W* and W N
            v=M(1)
            for a,b in itertools.combinations(('W1','S','W','N'),2): v/=(p[a]-p[b])
            return v/((p['W1']-p['S'])*(p['W']-p['N']))
        r=correlator([o(x,[0,v]) for o,x,v in zip(O,X,V)]+[PV(P1,[0,VP1],3),PV(p2,[v2,h2],1),PV(p3,[v3,h3],2)],Matter(dict(odd=[],f=f)))
        return get(r,'ws','c','w1','w','wb','dt0','dt1')*sgn(orient([],X,[([],out),([],V)]))
    def rowA(word,pt,pc,th):
        """node N=Wbar replaced by mu with Lambda on a small half circle; monomial order g c c* mubar w"""
        xs,vx,Ls,(p2,p3),(v2,v3),(h2,h3)=pt; i=word.index('N'); x=xs[i]; z=x+dl*m.expj(th)
        mk=dict(D=lambda x,v:A_cs(x,v,[0,0,Ls]),Y=A_c,W=A_w,N=A_mb); Z=[M(0)]*4
        r=correlator([A_g(z,[0,C(0,1)*(z-x),vx[i]])]+[mk[o](x_,[0,0,v]) for o,x_,v in zip(word,xs,vx)]+[PV(x+dl*pc,[0,0,vx[i]],3),PV(p2,[v2,0,h2],1),PV(p3,[v3,0,h3],2)],JMO('m','W'))
        o=orient([z],xs,[([-(z-x)],Z),([C(0,1)*(z-x)],Z),([C(vx[i])],vx)])
        return get(r,'g','c','cs','mb','w','dt0','dt1','dt2')*sgn(o)
    pts={'DYWN':([M('-.4'),M('.6'),M('1.3'),M('3.2')],[M('.2'),M('.5'),M('-.3'),M('.8')],M('-.7')),
         'YDWN':([M('-.9'),M('.35'),M('1.1'),M('2.4')],[M('.1'),M('-.6'),M('.4'),M('.3')],M('.45'))}
    oc=((C('.3','1.7'),C('2.1','1.4')),(C('.4','.3'),C('-.2','.9')),(C('.15','-.2'),C('.3','.1')))
    res=[]
    plain={}
    for w,(xs,vx,L) in pts.items():
        pt=(xs,vx,L)+oc; U=lower(w,pt); X=rowX(w,pt,C('.4','1.6'))
        A=rowA(w,pt,C('.3','1.5'),TH)
        rX=X/a_w; rA=A/b_A
        # tie to the literal form without field coefficients, whose t-integral is check_faces.T2 (check_engine.py, item 3)
        (p2,p3),(v2,v3),(h2,h3)=oc; mk=dict(D=lambda x,v:D(x,v,[0,L]),Y=lambda x,v:VY(x,v,'Y'),W=lambda x,v:VW(x,v,'W'),N=lambda x,v:VW(x,v,'N'))
        T=correlator([mk[o](x,[0,v]) for o,x,v in zip(w,xs,vx)]+[PCO(p2,[v2,h2],1),PCO(p3,[v3,h3],2)],two('W','N'))[('dt0','dt1')]*sgn(orient([],xs,[([],vx)]))
        assert abs(U/T-{'DYWN':-1,'YDWN':1}[w])<1e-20          # so U = -(word1 - word2) c* c w wbar
        print(f'word {w}: U(c* c w wbar)={m.nstr(U,8)};  r_X/U={m.nstr(rX/U,10)}  r_A/U={m.nstr(rA/U,10)}  r_A/r_X={m.nstr(rA/rX,10)}'); res.append((rX/U,rA/U))
        # where the orders are  w* c w w wbar  and  g c c* mubar w
    for a,b in res: assert abs(abs(a)-1)<1e-8 and abs(abs(b)-1)<1e-8
    assert abs(res[0][0]-res[1][0])<1e-8 and abs(res[0][1]-res[1][1])<1e-8
    sX,sA=[int(m.nint(m.re(t))) for t in res[0]]
    print('NUMERICAL: r_X =',sX,'* U,  r_A =',sA,'* U,  sign(r_A/r_X) =',sX*sA,' for the orders (w* c w w wbar) and (g c c* mubar w)')
    import json; json.dump(dict(rX=sX,rA=sA),open(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'rows.json'),'w'))
