"""Rebuild the illustrative limiting curves in Figure 1 (not proof inputs)."""
from pathlib import Path

from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.colors import HexColor
import numpy as np
from scipy.integrate import cumulative_simpson
from scipy.interpolate import PchipInterpolator

def curve(d,B,J):
    r = np.linspace(0.,1.,10001)
    f = 1-B*r**3*(1-.75*d*r)
    s = cumulative_simpson(3*B*r*r/f,x=r,initial=0)
    t = cumulative_simpson(B**(1/3)/f,x=r,initial=0)
    h = np.linspace(s[-1],4.,20001)
    Y = B+J*f[-1]*(-np.expm1(-(1-d)*(h-s[-1])))/(1-d)
    z = t[-1]+cumulative_simpson(Y**(-2/3)/3,x=h,initial=0)
    return PchipInterpolator(np.r_[s,h[1:]],np.r_[t,z[1:]])

wide = curve(.1066,.21795121144713,1.48499142079679)
small = curve(.4,.25818822331262,1.23189507501950)
def gap(x):
    s = -np.log1p(-x)
    return 1000*(small(s)-wide(s))

assert max(abs(gap(np.array([.3,.93])))) < 1.e-6
assert abs(gap(.70)-11.9923854)<1.e-5
c=Canvas(str(Path(__file__).with_name('readings.pdf')),pagesize=(470,175),invariant=1)
ink, teal, rust, grey = '#173348','#006B6B','#A33F19','#567080'
def label(x,y,t,align='left',col=ink,size=10,bold=False):
    c.setFont('Helvetica-Bold' if bold else 'Helvetica',size)
    c.setFillColor(HexColor(col))
    {'left':c.drawString,'mid':c.drawCentredString,'right':c.drawRightString}[align](x,y,t)
def segment(x,y,u,v,col,width=.55):
    c.setLineWidth(width); c.setStrokeColor(HexColor(col));c.line(x,y,u,v)
def X(x):return 34+420*(x-.10)/.87
def Y(y):return 82+3.12*y
label(5,160,'Half-duration difference, smaller horizon minus larger',bold=True,size=11)
label(455,160,'thousandths','right',grey,10)
for t in [-15,-10,-5,0,5,10,15]:
    segment(34,Y(t),454,Y(t),grey if t==0 else '#D7E3E7')
    label(27,Y(t)-3,str(t),'right',grey,9)
for x in [.1,.3,.5,.7,.93]:
    label(X(x),16,'%.2f'%x,'mid',grey,9)
label(465,16,'X','right',ink,10,True)
c.setDash(2,2)
for x in [.3,.7,.93]:segment(X(x),26,X(x),Y(gap(x)),grey)
c.setDash()
path=c.beginPath()
for i,x in enumerate(np.linspace(.1,.97,1201)):
    (path.lineTo if i else path.moveTo)(X(x),Y(gap(x)))
c.setLineWidth(1.9);c.setStrokeColor(HexColor(teal));c.drawPath(path)
for x in [.3,.7,.93]:
    c.setFillColor(HexColor(rust));c.circle(X(x),Y(gap(x)),3.6,stroke=0,fill=1)
for x in [.3,.93]:
    label(X(x)-4,Y(0)+10,'Match','right',rust,10,True)
label(X(.7),134,'+11.99','mid',rust,10,True)
c.save()
