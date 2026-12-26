"""Read the published shear correlators from the vector figures in the arXiv sources.

Usage: python extract.py DIR2211 DIR2601 > correlators.csv   (needs pymupdf)
DIR2211 holds shear_corr_broad.pdf from arXiv:2211.08230.
DIR2601 holds corr_shear_extra_tf0_final_all_1_25_2.pdf from arXiv:2601.14967v2.
Axis positions below are the tick marks in each figure. Values are G/G_norm.
"""
import sys
import pymupdf

print("source,T_over_Tc,tauT,ratio,error")
page = pymupdf.open(sys.argv[1] + "/shear_corr_broad.pdf")[0]
for d in page.get_drawings():
    if len(d["items"]) != 33:
        continue
    for i in d["items"]:
        if abs(i[1].x - i[2].x) < 0.01:
            k = round((i[1].x - 39) / (221.3 - 39) * 0.5 * 36)
            a, b = (1 - (p.y - 55.75) / (148.26 - 55.75) * 0.2 for p in i[1:3])
            print(f"2211.08230,1.5,{k/36:.5f},{(a+b)/2:.4f},{abs(a-b)/2:.4f}")
page = pymupdf.open(sys.argv[2] + "/corr_shear_extra_tf0_final_all_1_25_2.pdf")[0]
colour = {(0.0, 0.0, 0.5): 0.76, (0.0, 0.1, 1.0): 0.9, (0.0, 0.69, 1.0): 1.125,
          (1.0, 0.77, 0.0): 1.27, (1.0, 0.41, 0.0): 1.5, (0.95, 0.03, 0.0): 1.9,
          (0.5, 0.0, 0.0): 2.25}
for d in page.get_drawings():
    r, c, it = d["rect"], d.get("color"), d["items"]
    if not c or d["type"] != "s" or len(it) != 1 or it[0][0] != "l":
        continue
    c = tuple(round(v, 2) for v in c)
    # x > 56 skips the legend. Some series are shifted by 0.005 for display,
    # so snap to the nearest multiple of 1/72 not above the point.
    if c in colour and abs(r.x1 - r.x0) < 0.01 and r.y1 - r.y0 > 1 and r.x0 > 56:
        tau = 0.2 + (r.x0 - 111.35) / (368.8 - 111.35) * 0.3
        n = {1.9: 24, 2.25: 24}.get(colour[c], 36)
        k = round((tau - 0.0025) * n)
        val = lambda y: 1 - (y - 102.11) / (60.22 - 102.11) * -0.2
        a, b = val(r.y0), val(r.y1)
        print(f"2601.14967,{colour[c]},{k/n:.5f},{(a+b)/2:.4f},{abs(a-b)/2:.4f}")
