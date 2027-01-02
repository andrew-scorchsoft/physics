"""The sewn cell [Lambda,W;B] x lower four-open, as a boundary integral of beta, against
   -L4[X0 K] + L4[X0 K_v] + b-less contact   (D531; ../lower; ../projector).

Stokes: cell = -(seam lambda=1) - (left neck) + (right neck), units of i, left Y/C pole removed.
  python3 check_cell.py WORD PART    WORD 1|2, PART fill|collar   (each under 2 minutes; run the four side by side)
  python3 check_cell.py assemble     uses the recorded part values below (instant)
X0 is a genuine circle average. The fill does not depend on where X0 sits; the collar does, because xi(u) gives X a pole."""
import sys
LX0K={1:-0.000328538733,2:-0.007215975952}        # D531, +X0 K
LX0KV={1:-1.08031877055e-6,2:5.91981137533e-6}    # ../lower
BLESS={1:-4.41925971e-8,2:0.}                     # ../projector, sigma=-1
PK,PV=-3.194980381e-4,-2.21468107e-7              # left poles of X0 K and X0 K_v
REC={(1,'fill'):3.5943422e-4,(1,'collar'):-3.201601e-5,(2,'fill'):6.75051439e-3,(2,'collar'):4.7137996e-4}
POLE={'fill':-2.9807582e-4,'collar':-2.120046e-5}
BLIND={1:-3.2741422e-4,2:-7.22189576e-3}; BLINDPOLE=-3.1927657e-4   # ../blind, direct 3-d quadrature, one overall sign for both words
def part(word,name):
    import cell_boundary as cb, cell_necks as cn
    ch=cb.chain; f=lambda *a,**k:[c for c in ch(*a,**k) if c[-1]==(name=='fill')]; cb.chain=f; cn.chain=f
    n,nt,r,m=(12,16,.65,32) if name=='fill' else (16,24,.5,24)
    cb.circle(r,m); r0=1/36; i=0 if name=='fill' else 1
    s=cb.seam(word,n,nt); a=cn.neck('L',word,n,n+4,1e-3*r0)[i]; b=cn.neck('L',word,n,n+4,5e-4*r0)[i]; R=cn.neck('R',word,n,n+4,1e-5*r0)[i]
    val=(-s[name]-(2*b-a)+R).imag; pole=s['pole_'+name].imag
    print(word,name,'cell %.11f pole %.11f'%(val,pole)); assert abs(val-REC[word,name])<5e-9 and abs(pole-POLE[name])<5e-9
def assemble():
    for w in (1,2):
        c=REC[w,'fill']+REC[w,'collar']; e=-LX0K[w]+LX0KV[w]+BLESS[w]
        print('word',w,'boundary %.9f  -L4[X0K]+L4[X0Kv]+contact %.9f  vertical part %.3e vs %.3e'%(c,e,c+LX0K[w],LX0KV[w]+BLESS[w]))
        assert abs(c-e)<2e-8
        assert abs(c-(-LX0K[w]-LX0KV[w]-BLESS[w]))>1e-6    # sigma=+1 excluded
        assert abs(e+BLIND[w])<2e-10                        # blind direct integral
        if w==1: assert abs(e-BLESS[w]+BLIND[w])>4e-8       # dropping the b-less contact is excluded
    assert abs(-PK+PV+BLINDPOLE)<2e-10
    p=POLE['fill']+POLE['collar']; print('left pole %.10f vs %.10f'%(-p,-PK+PV)); assert abs(-p-(-PK+PV))<2e-9
    print('word1-word2 = %.9f i'%(-LX0K[1]+LX0KV[1]+BLESS[1]+LX0K[2]-LX0KV[2]-BLESS[2])); print('PASS')
if __name__=='__main__':
    assemble() if sys.argv[1:]==['assemble'] else part(int(sys.argv[1]),sys.argv[2])
