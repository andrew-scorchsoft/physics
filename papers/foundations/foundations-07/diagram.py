"""Generate the two boundary plots used in paths.tex (requires ReportLab)."""
from math import sqrt
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.colors import HexColor

c = Canvas("edge.pdf", pagesize=(480, 176), invariant=1)
ink, teal, rust, grey = map(HexColor, ["#153348", "#006967", "#A14226", "#CCD9DB"])


def excess(d, p, k):
    t = 1 - 1/d
    a = 1/d + t*p/k
    b = max(0, 1/d - t*p/(d-k))
    w = (1-a-b+sqrt((1-a-b)**2+4*(d-1)*a*b))/(2*t)
    return w*w+p*p-1


for d, left, color, jump in [(5, 37, teal, .75), (6, 279, rust, .8)]:
    def point(p, y):
        return left+191*p, 125+1200*y

    c.setFont("Helvetica-Bold", 11)
    c.setFillColor(color)
    c.drawString(left, 162, f"{d} paths")
    c.setFont("Helvetica", 9)
    c.setFillColor(ink)
    c.drawRightString(left+191, 162, "Max sum of squares minus 1")
    for y in [.02, 0., -.02, -.04, -.06, -.08]:
        c.setStrokeColor(ink if y == 0 else grey)
        c.setLineWidth(.9 if y == 0 else .45)
        c.line(*point(0,y), *point(1,y))
        c.drawRightString(left-6, point(0,y)[1]-3, f"{y:.2f}")
    for x in [0, .25, .5, .75, 1]:
        c.drawCentredString(point(x,0)[0], 16, f"{x:g}")
    c.drawCentredString(left+95.5, 3, "Population bias  P")
    c.setLineWidth(1.7)
    c.setStrokeColor(color)
    for start, stop, ks in [(0,jump,[2] if d==5 else [2,3]),(jump,1,[1])]:
        path = c.beginPath()
        for i in range(301):
            p = start+(stop-start)*i/300
            y = max(excess(d,p,k) for k in ks if p <= (d-k)/(d-1)+1e-12)
            (path.lineTo if i else path.moveTo)(*point(p,y))
        c.drawPath(path)
    for k in [1,2]:
        c.setFillColor(color if k==2 else HexColor("#ffffff"))
        c.circle(*point(jump, excess(d,jump,k)), 2.5, fill=1)
c.save()
