"""Render the timing-slope separation of the two input splines, not proof data."""
from pathlib import Path
from runpy import run_path

import numpy as np
from scipy.integrate import solve_ivp
from sympy import lambdify
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor

base = Path(__file__).resolve().parent
source = run_path(str(base.parents[2]/'explorations/stable-shear/verify.py'))
coeff, rows = source['profiles']()
C0 = float(coeff[source['c0']])
b, d = source['b'], source['d']
knots = np.array(source['knots'], float)
settings = np.geomspace(1., 1200., 701)
profiles = []
for cells in rows:
    vs = [lambdify(b, F.as_expr()/d, 'math') for _, _, _, F in cells]

    def ode(s, y):
        x = float(y[0])**(1/3)
        return [3*vs[np.searchsorted(knots,x)](x)/C0]

    sol = solve_ivp(ode, (0., settings[-1]), [0.], t_eval=settings,
                    method='DOP853', max_step=1, rtol=1e-12, atol=1e-13)
    assert sol.success
    profiles.append(sol.y[0]**(-2/3))
gap = 100*(profiles[1]/profiles[0]-1)
assert np.max(np.abs(gap[settings<=2.7])) < 1.e-7
assert abs(gap[-1] - 100*1191/38809) < .001

c = canvas.Canvas(str(base/'separation.pdf'), pagesize=(460,160), invariant=1)
c.setTitle('Relative separation of timing slopes')
ink, teal, rust, dim, grid = map(HexColor,
    ['#173348','#006c6d','#a64422','#446173','#d9e3e8'])

def label(x, y, t, colour=dim, size=9, align='left', bold=False):
    c.setFillColor(colour)
    c.setFont('Helvetica-Bold' if bold else 'Helvetica',size)
    {'left': c.drawString,'right':c.drawRightString,'mid':c.drawCentredString}[align](x,y,t)

def line(x,y,X,Y,col=grid,w=.5):
    c.setStrokeColor(col)
    c.setLineWidth(w)
    c.line(x,y,X,Y)

def X(u): return 25+422*np.log(u)/np.log(settings[-1])
def Y(v): return 27+30*v

label(1,146,'Relative difference in timing slopes',ink,11,bold=True)
label(448,146,'Branch II relative to branch I',dim,9,'right')
c.setFillColor(HexColor('#e5f3f0'))
c.rect(X(1),Y(0),X(2.7)-X(1),107,stroke=0,fill=1)
for j in range(4):
    line(25,Y(j),447,Y(j),grid if j else dim)
    label(20,Y(j)-3,str(j)+'%',align='right')
for j in (1,2.7,10,30,100,300,1000):
    line(X(j),23,X(j),27,dim)
    label(X(j),13,f'{j:,}',align='mid')
label(30,95,'Matched',teal,9,bold=True)
label(30,84,'window',teal,9,bold=True)
c.setDash(3,2)
line(X(2.7),27,X(2.7),134,teal)
line(X(50),Y(3.0689),447,Y(3.0689),rust)
c.setDash()
label(445,125,'Horizon limit   3.0689%',rust,9,'right',True)
p = c.beginPath()
for i,(s,v) in enumerate(zip(settings,gap)):
    (p.lineTo if i else p.moveTo)(X(s),Y(v))
c.setStrokeColor(teal)
c.setLineWidth(2.2)
c.drawPath(p)
label(232,1,'Work setting s  (log scale)',ink,9,'mid')
c.showPage()
c.save()
