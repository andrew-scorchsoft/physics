from thermo import *; from scipy.interpolate import CubicSpline as CS, PchipInterpolator as PC
H='../cl-heavy/'
L=dict(); 
for f in glob.glob(H+'bare_A_n8_a*.pkl'): a,p=pr_smooth(f); L[a]=p
for f in glob.glob(H+'bare_C_n8_a*.pkl'): a,p=pr_smooth(f); L[a]=p
a=np.array(sorted(L)); a=a[a>5]; pb=CS(a,[L[x] for x in a])
# star
S=[(6.8185,float(pb(6.8185)))]
for f in ('h_D8_r1_n8_73_26_k5','h_D8_r1_n8_73_26_k10','c8b_k5','r8b_k5','c8b_k10','r8b_k10','v8hi_k5','v8hi_end'): S.append(pr_smooth(H+f+'.pkl'))
S=np.array(S); ds=PC(S[:,0],S[:,1]-pb(S[:,0])); print('star-bare prho',np.round(S[:,1]-pb(S[:,0]),5)); Gs=lambda x:-ds.integrate(6.8185,x)
for x in (7.1,7.2,7.2445): print('star  a %.4f  G-Gb %.6f'%(x,Gs(x)))
# near-extremal bare hole along X1 (T=7.4e-4)
P=[]
for k in range(0,int(sys.argv[1])+1):
    g,U=load('X1_k%d.pkl'%k) if k else load('X1_k1.pkl'); d=g.info(U); 
    if k: P.append((d['a'],pr_hole(g,U)-float(pb(d['a'])),d['rp'],d['T']))
P=np.array(sorted(P)); print('hole-bare prho',np.round(P[:,:3],5)); 
for ast in (6.985,6.99):
    x=np.sqrt(np.r_[ast,P[:,0]]-ast); y=np.r_[0,P[:,1]]; s=CS(x,y*2*x); 
    for q in (7.1,7.2,7.2439): print('a*',ast,'ext hole a %.4f G-Gb %.6f'%(q,-s.integrate(0,np.sqrt(q-ast))))
