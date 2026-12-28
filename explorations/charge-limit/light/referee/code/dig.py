import re,sys,numpy as np
def polys(fn):
    t=open(fn).read(); toks=t.split(); out=[];cur=[];st=[]
    for k in toks:
        try: st.append(float(k)); continue
        except ValueError: pass
        if k=='m':
            if len(cur)>1: out.append(np.array(cur))
            cur=[st[-2:]]
        elif k=='l': cur.append(st[-2:])
        elif k in('S','h','f','re','c','n'):
            if len(cur)>1: out.append(np.array(cur))
            cur=[]
        st=[]
    return out
if __name__=='__main__':
    for p in polys(sys.argv[1]):
        if len(p)>6: print('CURVE',len(p),p[0],p[-1])
        elif len(p)==2 and np.abs(p[0]-p[1]).max()>2.9 : print('seg',p[0],p[1])
