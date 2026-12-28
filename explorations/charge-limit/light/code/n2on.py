from bare import *
prof=lambda R:1/(1+R*R)
for f in ('1.7500','2.0000','2.1250','2.2500','2.3125'):
    d=pickle.load(open('bare_B_n2_a%s.pkl'%f,'rb'))
    for al in (1.5,d['al']):
        g=G2(d['nt'],d['y'],2.,2.,al=al,prof=prof); print(f,'al',al,'(file %.2f)'%d['al'],'qmin/q_W',qmin(g,d['U'],2.)/2,flush=True)
