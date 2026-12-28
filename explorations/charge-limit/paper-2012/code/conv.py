import sys; sys.path.insert(0,'.')
from eps import parse
D='../dl/x/'
c1=lambda P,l,b:[(c,d,p) for c,d,w,p in P if c!=(0,0,0)]
P=c1(parse(D+'phase_diagram.eps'),0,0)
for c,d,p in P: print('fig4',c,[(round((x-3330)/20693,4),round((y-2112)/1537.4,3)) for x,y in p])
for f,y0,yu in(('small_q_m',2661,1511.9),('large_q_m',2479,1147.5)):
    for c,d,p in c1(parse(D+f+'.eps'),0,0):
        L=max(x for x,y in p)<8895
        g=(lambda x:(x-1778)/1823.7) if L else (lambda x:1+(x-10075)/1317)
        print(f,'left' if L else 'right',c,d,[(round(g(x),3),round((y-y0)/yu,3)) for x,y in p])
for c,d,p in c1(parse(D+'omega_mass.eps'),0,0):
    L=max(x for x,y in p)<8895
    g=(lambda x:2+(x-3445)/11112) if L else (lambda x:2+(x-10145)/8367)
    print('fig5','left' if L else 'right',c,[(round(g(x),4),round((y-1905)/1190.6,3)) for x,y in p])
