# parse IDL EPS: polylines by colour. usage: python -I eps.py file
import sys,re
def parse(fn):
    t=open(fn,errors='replace').read(); t=t[t.index('%%EndPageSetup')+14:]
    t='\n'.join(l for l in t.split('\n') if not l.startswith('%'))
    tok=t.split(); st=[]; cur=None; pl=[]; out=[]; col=(0,0,0); dash='L0'; lw=20
    def flush():
        nonlocal pl
        if len(pl)>1: out.append((col,dash,lw,pl))
        pl=[cur] if cur else []
    for k in tok:
        try: st.append(float(k)); continue
        except ValueError: pass
        if k=='M': flush(); cur=(st[-2],st[-1]); pl=[cur]
        elif k=='P': cur=(st[-2],st[-1]); pl.append(cur)
        elif k=='R': cur=(cur[0]+st[-2],cur[1]+st[-1]); pl.append(cur)
        elif k in('D','C'): flush(); pl=[cur] if cur else []
        elif k=='setrgbcolor': col=tuple(st[-3:])
        elif re.fullmatch('L[0-5]',k): dash=k
        elif k=='setlinewidth': lw=st[-1]
        st=[]
    flush(); return out
if __name__=='__main__':
    for c,d,l,p in parse(sys.argv[1]):
        if c!=(0,0,0) or len(p)>30 or max(abs(p[0][0]-p[-1][0]),abs(p[0][1]-p[-1][1]))>1500: print(c,d,l,len(p),p[:60])
