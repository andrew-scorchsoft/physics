# fixed amplitude, lower the fluid strength B, starting from the large-a solution at B=30
import warnings; warnings.filterwarnings('ignore')
from cont import *
def down(h,r,B0,a,Bmin,dl=.1,tmax=200,tol=1e-6,tail=8,sgn=-1):
    T=time.time(); x,v,p=from_shoot(r['y0'],r['b0'],B0,h,max(r['xedge'],1)+tail); s=solve(B0,h,x,v,p,'a',a,tol)
    if not s.success: print('start fail'); return
    B=B0;j=info(s,B,h);st=dl;out=[(B,j,s)]
    while B*sgn<Bmin*sgn and st>1e-4 and time.time()-T<tmax:
        Bn=B*np.exp(sgn*st); x,v=thin(*regrid(s.x,s.y,max(j['xedge'],1)+tail)); s2=solve(Bn,h,x,v,s.p,'a',a,tol,nmax=12000)
        if s2.success:
            j2=info(s2,Bn,h)
            if abs(np.log(j2['K0']/j['K0']))<.5:
                B,s,j=Bn,s2,j2; out.append((B,j,s)); st=min(st*1.4,.2)
                print('  B %.4f a %.4f b0 %.5f y0 %.5f K0 %.5g Kmax %.5g xK %.2f xedge %.2f ymin %.4f n %d xx %.0e'%(B,j['a'],j['b0'],j['y0'],j['K0'],j['Kmax'],j['xK'],j['xedge'],j['ymin'],j['nodes'],j['xx']),flush=True); continue
        st/=2
    print('stop B %.4g st %.1e t %.0f'%(B,st,time.time()-T),flush=True); return out
if __name__=="__main__":
    o=json.load(open('tr_h0.5_B30.json')); a=float(sys.argv[1]); r=min(o,key=lambda r:abs(r['a']-a)); print('from',r['a']); down(.5,r,30.,r['a'],float(sys.argv[2]),tmax=float(sys.argv[3]))
