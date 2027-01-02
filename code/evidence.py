"""Bayesian evidence for four models of the measured values of G (Pitkin 2015, EPL 111, 30002).

Written from the description and the public notebook (github.com/mattpitkin/periodicG),
with the same data, priors and grids. H1: constant. H2: constant + extra noise.
H3: constant + sine. H4: constant + sine + extra noise.
Run:  python code/evidence.py              (same grids as the notebook, about 1 minute)
      python code/evidence.py fine 0       (finer grids in amplitude and period; 0 or 1 = data set)
"""
import csv, os, sys
import numpy as np

W = 2 * np.pi
HERE = os.path.dirname(os.path.abspath(__file__))
FINE = "fine" in sys.argv

# Data set A: read from Fig. 1 of Anderson et al. 2015, as in the notebook. G in 1e-11 SI.
slope = 34 / (674.04 - 92.79)
gs = (6.676 - 6.672) / (372.31 - 96.28)
tA = (np.array([108.17, 365.87, 388.94, 425.48, 437.50, 452.08, 475.48, 492.79,
                528.44, 552.61, 574.52, 649.52]) - 92.79) * slope
GA = np.array([6.67248, 6.67398, 6.67228, 6.674255, 6.67559, 6.672 + gs * (249.17 - 96.28),
               6.67387, 6.67234, 6.674252, 6.67554, 6.67349, 6.67191])
eA = np.array([43, 70, 87, 9.2, 27, (316.94 - 249.17) * gs * 1e5, 27, 14, 12, 16, 18, 99]) * 1e-5
dA = np.full(12, 0.25)
dA[[7, 11]] = 1 / 52

# Data set B: Schlamminger, Gundlach & Newman 2015, as in the notebook.
dates = ["1980-09-19", "1990-06-09", "1996-03-15", "1997-09-09", "2000-03-29", "2000-11-02",
         "2001-03-06", "2001-08-21", "2002-07-11", "2004-05-28", "2007-04-20", "2008-10-27",
         "2007-10-25", "2000-10-23", "2002-04-18", "2006-04-26", "2013-07-08"]
tB = (np.array(dates, "datetime64[D]") - np.datetime64("1981-01-01")).astype(float) / 365.25
GB = np.array([6.6726, 6.6729, 6.674, 6.6723, 6.674255, 6.67559, 6.67422, 6.67425, 6.67387,
               6.67234, 6.67352, 6.67346, 6.67554, 6.67435, 6.67408, 6.67455, 6.67191])
eB = np.array([50, 50, 70, 90, 9.2, 27, 98, 12, 27, 14, 19, 21, 16, 10, 15, 13, 99]) * 1e-5
dB = np.array([8.4, 767, 30.2, 14.4, 7.8, 15, 33.6, 4.2, 45, 5, 12, 7.8, 27.6, 7.6, 9.6, 7.2, 1.4]) / 365.25


def lse(a, axis=None):
    k = a.max(axis=axis, keepdims=True)
    r = k + np.log(np.exp(a - k).sum(axis=axis, keepdims=True))
    return r.item() if axis is None else np.squeeze(r, axis)


def trap(x):
    """log of the trapezium weights"""
    d = np.diff(x)
    w = np.zeros(len(x))
    w[:-1] += d / 2
    w[1:] += d / 2
    return np.log(w)


# Prior ranges. As in the notebook, all of them come from data set A.
sm = GA.std() / 12 ** 0.5
lo, hi = eA.min(), np.ptp(GA)
gap = np.diff(np.sort(tA)[1:])
f = 2 if FINE else 1
mu = np.linspace(GA.mean() - 6 * sm, GA.mean() + 6 * sm, 15)
S = np.linspace(lo, hi, 20)
A = np.linspace(lo, hi, 15 * f)
F = np.linspace(0, W, 15)
P = np.linspace(2 * gap.min(), 2 * gap.max(), 25 * f)
lmu = trap(mu) - np.log(12 * sm)              # uniform prior on mu_G, 1/(12 sm)
lphase = trap(F)[:, None] - np.log(W) + trap(P) - np.log(P[-1] - P[0])
SI = np.log(1e11)                             # the notebook works in SI units


def scale_prior(x, kind):
    return trap(x) + (-np.log(x * np.log(hi / lo)) if kind == "Jeffreys" else -np.log(hi))


def evidences(t, G, e, dt, back, ahead, kind):
    n = len(t)
    T = np.linspace(t - back * dt, t + ahead * dt, 11).T
    # Notebook quirk kept on purpose: the time step of the first point is used for every
    # point. It adds the same constant to all four models, so it does not change any odds.
    w = np.ones(11)
    w[[0, -1]] = 0.5
    lw = np.log(w * (T[0, 1] - T[0, 0])) - 0.5 * np.log(W) - np.log(dt)[:, None] \
        - 0.5 * ((T - t[:, None]) / dt[:, None]) ** 2

    def like(sig, shape, lp):
        v = e ** 2 + sig ** 2
        out = []
        for m, l in zip(mu, lmu):
            q = np.exp(-0.5 * (G[:, None] - m - shape) ** 2 / v[:, None] + lw).sum(-1)
            out.append(lse(lp + (np.log(q + 1e-300) - 0.5 * np.log(W * v)).sum(-1)) + l)
        return lse(np.array(out))

    zero = np.zeros((1, n, 11))
    sine = np.sin(F[:, None, None, None] + W * T / P[:, None, None])
    lS, lA = scale_prior(S, kind), scale_prior(A, kind)
    wave = lambda s: lse(np.array([like(s, a * sine, lphase) + b for a, b in zip(A, lA)]))
    z = [like(0, zero, 0.0), lse(np.array([like(s, zero, 0.0) + b for s, b in zip(S, lS)])),
         wave(0.0), lse(np.array([wave(s) + b for s, b in zip(S, lS)]))]
    return np.array(z) + n * SI


# Values printed in the notebook (cells 8-17 and 31-37)
PUB = {("Anderson", "Jeffreys"): (228.740943, 361.196085, 330.916575, 331.258966),
       ("Anderson", "uniform"): (228.740943, 361.389845, 331.396417, 330.606819),
       ("Schlamminger", "Jeffreys"): (371.183831, 511.369978, 436.971184, 481.456112),
       ("Schlamminger", "uniform"): (371.183831, 511.356307, 436.955087, 480.807445)}

if __name__ == "__main__":
    miss = -np.log(12 * sm * 1e-11)           # the prior on mu_G, in SI units
    print("log prior on mu_G missing from H3 and H4: %.3f in SI, %.3f if G is in 1e-11 SI" % (miss, miss - SI))
    rows = []
    sets = (("Anderson", (tA, GA, eA, dA, 2.5, 0.0)), ("Schlamminger", (tB, GB, eB, dB, 2.5, 2.5)))
    if FINE:
        sets = sets[int(sys.argv[2]):][:1]
    for name, d in sets:
        for kind in ("Jeffreys",) if FINE else ("Jeffreys", "uniform"):
            z = evidences(*d, kind)
            pub = np.array(PUB[name, kind])
            asin = z - np.array([0, 0, miss, miss])     # what the notebook computes
            print("\n%s, %s priors%s" % (name, kind, ", fine grids" if FINE else ""))
            print("  notebook output          ", pub.round(2))
            print("  here, term left out      ", asin.round(2))
            print("  here, term included      ", z.round(2))
            print("  ln odds H2/H3 and H2/H4: published %.1f %.1f, corrected %.1f %.1f"
                  % (pub[1] - pub[2], pub[1] - pub[3], z[1] - z[2], z[1] - z[3]))
            rows += [[name, kind, "H%d" % (i + 1), "%.2f" % pub[i], "%.2f" % asin[i], "%.2f" % z[i]] for i in range(4)]
    if not FINE:
        with open(os.path.join(HERE, "..", "results", "evidence.csv"), "w", newline="") as h:
            c = csv.writer(h)
            c.writerow(["data", "prior", "model", "ln_Z_notebook", "ln_Z_here_term_missing", "ln_Z_here_term_included"])
            c.writerows(rows)
