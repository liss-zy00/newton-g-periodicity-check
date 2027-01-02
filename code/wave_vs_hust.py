"""Does the 5.9-year wave proposed in 2015 agree with the HUST measurements of 2014-2018?

The curve is used as published, without refitting. HUST gives only the year of each
campaign, so the date most favourable to the curve is also tried for each point.
G in 1e-11 SI.
"""
import csv, os
import numpy as np
from itertools import product

W = 2 * np.pi
CURVES = {  # mean, amplitude, date of maximum, period
    "Anderson 2015": (6.673899, 0.001619, 2001.70, 5.899),
    "Schlamminger 2015 (corrected dates)": (6.67359, 0.00107, 2001.20, 5.93)}
# campaign, first date, last date, G, sigma, part of sigma shared within the method
# G: mean of the runs in the source data of Fig. 2 of Li et al. 2018, Nature 560, 582
HUST = [("swing", "2014", 2014.0, 2015.0, 6.674187, 9.5e-5, 7.0e-5),
        ("swing", "2015", 2015.0, 2016.0, 6.674237, 21.9e-5, 7.0e-5),
        ("swing", "2016", 2016.0, 2017.0, 6.674270, 9.4e-5, 7.0e-5),
        ("swing", "2017", 2017.0, 2018.0, 6.674061, 11.6e-5, 7.0e-5),
        ("rotating", "2014-15", 2014.0, 2016.0, 6.674534, 9.5e-5, 7.2e-5),
        ("rotating", "2016", 2016.0, 2017.0, 6.674375, 8.3e-5, 7.2e-5),
        ("rotating", "2017-18", 2017.0, 2018.33, 6.674535, 7.8e-5, 7.2e-5)]


def chi2(method, pred, free_offset):
    h = [r for r in HUST if r[0] == method]
    y = np.array([r[4] for r in h]) - pred
    s, c = np.array([r[5] for r in h]), np.array([r[6] for r in h])
    if free_offset:                      # only the shape: the offset of the apparatus is fitted
        w = 1 / (s ** 2 - c ** 2)
        return (w * (y - (w * y).sum() / w.sum()) ** 2).sum()
    C = np.diag(s ** 2 - c ** 2) + np.outer(c, c)
    return y @ np.linalg.solve(C, y)


out = []
for name, (m, a, t0, p) in CURVES.items():
    f = lambda t: m + a * np.cos(W * (t - t0) / p)
    print("\n" + name)
    for r in HUST:
        t = np.linspace(r[2], r[3], 400)
        out.append([name, r[0], r[1], "%.6f" % r[4], "%.6f" % r[5], "%.5f" % f(t).min(), "%.5f" % f(t).max()])
        print("  %-8s %-8s measured %.6f(%.0f)  curve %.5f to %.5f" % (r[0], r[1], r[4], r[5] * 1e6, f(t).min(), f(t).max()))
    for method in ("swing", "rotating"):
        h = [r for r in HUST if r[0] == method]
        g = [np.linspace(r[2], r[3], 41 if len(h) == 3 else 21) for r in h]
        pr = [np.array([f(t) for t in c]) for c in product(*g)]
        for free in (False, True):
            print("  %-8s %d points, best dates, %-22s chi2 = %.0f" % (
                method, len(h), "offset fitted:" if free else "curve as published:", min(chi2(method, x, free) for x in pr)))
with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results", "wave_vs_hust.csv"), "w", newline="") as h:
    c = csv.writer(h)
    c.writerow(["curve", "method", "years", "G_measured_1e-11", "sigma", "curve_min", "curve_max"])
    c.writerows(out)
