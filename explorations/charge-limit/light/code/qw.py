# qw.py src best.pkl name f : at q = q_W exactly, carry src to the edge field of best.pkl times f, go down to the onset, then up in amplitude, round any fold and beyond.  a = amplitude relative to the best field
import light; from light import *; from homo2 import homo,full; from search import *
src,best,name,f=sys.argv[1:4]+[float(sys.argv[4])]; CNT=int(os.environ.get('CNT','12')); tm=float(os.environ.get('TM','3000')); PST=float(os.environ.get('PST','0')); side=os.environ.get('SIDE','up')
bb=Br.load(best,name,'q'); tg=full(bb); tg=[t for t in tg if t[0]!=0]
b=Br.load(src,name,'a'); b.name=name; b.d=None
if os.path.exists('sol/%s_s.pkl'%name): b=Br.load('sol/%s_s.pkl'%name,name,'a'); b.name=name; b.tangent()
else:
    if getattr(b,'oldmap',False): assert b.regrid(NY,NT,alfor(b),kpar(b))
    assert abs(b.g.q/b.g.De-1)<1e-9
    assert homo(b,[[t[0]*f]+t[1:] for t in tg],NY,NT,save='h'); sp=full(b); b.g.mode='a'; setspec(b,[[t[0]/f]+t[1:] for t in sp]); b.a=f; b.g.a0=f; b.tan=None; b.cur=None; b.tangent(); b.save('s')
S=(b.g,b.U,b.a); b.rec('start')
if side=='up' and not os.environ.get('NODOWN'):
    b.tan=(-b.tan[0]*np.sign(b.tan[1]),-abs(b.tan[1])); print('DOWN',run(b,h=1.,hmax=12.,nmax=40,tmax=1200,stop=lambda b:b.d['Phimax']<.05,ny=NY,nt=NT)); b.save('onset'); print('near onset a %.5f Phi %.4f'%(b.a,b.d['Phimax']),flush=True)
    b=Br.load('sol/%s_s.pkl'%name,name,'a'); b.name=name; b.tangent(); b.rec('start again')
s=1 if side=='up' else -1; b.tan=(b.tan[0]*np.sign(b.tan[1])*s,abs(b.tan[1])*s); b.k=100
if os.environ.get('HM'): pass
cnt=[0]
def stop(b): cnt[0]+=b.tan[1]*s<0; return cnt[0]>=CNT or b.a>1.5 or b.a<.4 or (cnt[0]>0 and b.d['Phimax']<PST) or b.d['Kmax']>float(os.environ.get('KST','1e7'))
print('UP' if s>0 else 'FROM ABOVE',run(b,h=float(os.environ.get('HI','1')),hmax=float(os.environ.get('HM','4')),nmax=90,tmax=tm,stop=stop,ny=NY,nt=NT)); b.save('end')
