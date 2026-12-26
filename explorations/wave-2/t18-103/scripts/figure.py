"""Reads the coloured squares out of the vector figures of arXiv:1907.07153v2 (its Fig. 2) and compares them with the truth.
The figures are not in this repository. Download the source of 1907.07153v2 from arXiv, unpack it somewhere else, then:
    python figure.py PATH_TO/fig
Colours: yellow = the paper says unbounded, green or blue = the paper says bounded."""
import re, sys, zlib
import numpy as np
from lrmodel import published_list, reduced
B = dict(l1=1, l2=.5, l3=3, l4=-.5, r1=1, r2=.5, r3=3, r4=-.5, a1=.5, a3=.5)
def squares(f):
    d = open(f, 'rb').read()
    t = max((zlib.decompress(m.group(1)) for m in re.finditer(rb'stream\r?\n(.*?)endstream', d, re.S) if m.group(1)[:1] == b'x'), key=len).decode('latin1')
    img = np.full((100, 98), -1); col = None
    for m in re.finditer(r'([\d.]+) ([\d.]+) ([\d.]+) rg|([-\d.]+) ([-\d.]+) ([-\d.]+) ([-\d.]+) re', t):
        if m.group(1): col = tuple(float(m.group(i)) for i in (1, 2, 3)); continue
        x, y, w, h = (float(m.group(i)) for i in (4, 5, 6, 7))
        if w > 4: continue
        i, j = round((x - 55.023)/2.98506), round((304.977 - y - h)/(298.508/98))
        img[i, j] = 0 if col[0] > .9 else (1 if col[0] > .4 else 2)
    assert (img >= 0).all(); return img
if __name__ == '__main__':
    for p, X, Y in (('plot1', 'l3', 'l1'), ('plot5', 'a3', 'l1'), ('plot4', 'a1', 'r1'), ('plot2', 'r3', 'r1')):
        I = squares(f'{sys.argv[1]}/{p}.pdf'); wrong = []; odd = []
        for i in range(100):
            for j in range(98):
                x = round(-5 + .1*i, 1); y = round(-4.8 + .1*j, 1) if p != 'plot2' else -5 + 10*(j + .5)/98
                if y <= 1e-9: assert I[i, j] == 0; continue
                c = dict(B); c[X], c[Y] = x, y; ok = published_list(c); true = reduced(c, 61) > 0
                if ok != true: wrong.append((x, round(y, 3), 'list accepts, unstable', ['paper: unbounded', 'paper: bounded (green)', 'paper: bounded (blue)'][I[i, j]]) if ok else (x, round(y, 3), 'list rejects, stable'))
                if (I[i, j] > 0) != true: odd.append((x, round(y, 3), 'truth ' + str(true)))
        print(f'plane ({X},{Y}): 9800 squares. List against truth: {wrong or "no difference"}. Paper colours against truth: {odd or "no difference"}')
