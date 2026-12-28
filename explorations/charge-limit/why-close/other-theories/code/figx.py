import pdfplumber,sys,numpy as np
def tab(f,xt,yt):
    p=pdfplumber.open(f).pages[0]
    lab=[c for c in p.chars if 'Helvetica' in c['fontname']]
    # y labels: leftmost cluster; x labels: bottom row
    xs=sorted((c['x0']+c['x1'])/2 for c in lab); 
    bot=max(c['top'] for c in lab); bx=[c for c in lab if abs(c['top']-bot)<2]; ly=[c for c in lab if abs(c['top']-bot)>=2]
    def clus(v,g):
        v=sorted(v);o=[[v[0]]]
        for x in v[1:]:
            if x-o[-1][-1]<g:o[-1].append(x)
            else:o.append([x])
        return [np.mean(z) for z in o]
    cx=[ (min(z),max(z)) for z in []]
    X=[];cur=None
    for c in sorted(bx,key=lambda c:c['x0']):
        if cur and c['x0']-cur[1]<2: cur[1]=c['x1']
        else: cur=[c['x0'],c['x1']];X.append(cur)
    X=[(a+b)/2 for a,b in X]; Y=clus([(c['top']+c['bottom'])/2 for c in ly],3)
    print(f.split('/')[-1],'nx',len(X),len(xt),'ny',len(Y),len(yt))
    px=np.polyfit(X,xt,1);py=np.polyfit(Y,yt,1); print('  lin resid',abs(np.polyval(px,X)-xt).max(),abs(np.polyval(py,Y)-yt).max())
    out={}
    for c in p.chars:
        if 'MathematicaSans' in c['fontname']: out.setdefault((c['text'],tuple(c['non_stroking_color'] or ())),[]).append((np.polyval(px,(c['x0']+c['x1'])/2),np.polyval(py,(c['top']+c['bottom'])/2)))
    for c in p.curves:
        k=c.get('non_stroking_color')
        if k and len(k)==3 and k[0]>.9 and k[1]<.1 and c['width']<8: out.setdefault(('red',tuple(k)),[]).append((float(np.polyval(px,(c['x0']+c['x1'])/2)),float(np.polyval(py,(c['top']+c['bottom'])/2))))
    return out
G=sys.argv[1]+'/'
yt=[2.0,1.8,1.6,1.4,1.2,1.0,.8,.6]
for f,xt in (('dilatonic_alpha_1oversqrt3.pdf',range(0,15,2)),('dilatonic_alpha_0_9.pdf',range(0,61,10)),('dilatonic_alpha_sqrt3.pdf',range(0,21,5))):
    o=tab(G+f,list(xt),yt)
    for k,v in o.items():
        v.sort(); print('  ',k[0],[round(z,2) for z in k[1]],len(v),'raw first',[(round(float(a),2),round(float(b),3)) for a,b in v[:2]],'last',[(round(float(a),2),round(float(b),3)) for a,b in v[-6:]])
