import pdfplumber,json,sys
B='./paper/src/'
out={}
for f,y1,y0,ymax in (('QN',None,None,16),('psi0',None,None,5)):
    p=pdfplumber.open(B+f+'_Omega_lambda_m1o6_allp01_new.pdf').pages[0]
    L=p.lines
    xs=sorted(set(round(v,3) for l in L for v in(l['x0'],l['x1'])));ys=sorted(set(round(v,3) for l in L for v in(l['y0'],l['y1'])))
    r=p.rects; print(f,[(q['x0'],q['x1'],q['y0'],q['y1']) for q in r]);
    from collections import Counter
    print(sorted((round(l['x0'],3),round(l['y0'],3),round(l['x1'],3),round(l['y1'],3)) for l in L)[:40])
    out[f]=[(c['stroking_color'],[(a,283.465-b) for a,b in c['pts']]) for c in p.curves]
json.dump(out,open('../out/fig.json','w'))
