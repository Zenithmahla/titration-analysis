"""
Potentiometric titration analysis: locating the end point and estimating pKa
from pH vs volume data.

Three end-point methods are compared:
  1. maximum of the first derivative dpH/dV
  2. zero crossing of the second derivative d2pH/dV2
  3. Gran plot (linearisation of the data before the end point)

A forward model based on the full charge balance is used both to generate
test data and to fit Ka and the end point directly.
"""

import numpy as np
from scipy.optimize import brentq, curve_fit

KW = 1.0e-14


# ---- forward model -------------------------------------------------------

def ph_weak_acid(Vb, Ca, Va, Cb, Ka, Kw=KW):
    """pH during titration of a monoprotic acid HA (Ca, Va) with NaOH (Cb).

    Volumes in mL, concentrations in mol/L. Solves the charge balance
        [H+] + [Na+] = [OH-] + [A-]
    exactly, so it is valid at every point including V = 0 and the end point.
    A very large Ka (e.g. 1e6) gives the strong-acid curve.
    """
    Vb = np.atleast_1d(np.asarray(Vb, dtype=float))
    pH = np.empty_like(Vb)
    for i, vb in enumerate(Vb):
        Vt = Va + vb
        cA = Ca * Va / Vt    # total acid (HA + A-) after dilution
        cNa = Cb * vb / Vt

        def balance(log_h):
            h = 10.0**log_h
            return h + cNa - Kw / h - cA * Ka / (Ka + h)

        pH[i] = -brentq(balance, -14.5, 1.0)
    return pH


# ---- end-point detection --------------------------------------------------

def first_derivative(V, pH):
    """Midpoint first derivative. Returns (V_mid, dpH/dV)."""
    V, pH = np.asarray(V), np.asarray(pH)
    return 0.5 * (V[1:] + V[:-1]), np.diff(pH) / np.diff(V)


def second_derivative(V, pH):
    Vm, d1 = first_derivative(V, pH)
    return 0.5 * (Vm[1:] + Vm[:-1]), np.diff(d1) / np.diff(Vm)


def endpoint_first_derivative(V, pH):
    """Fit a parabola through the three points around the peak of dpH/dV.
    This gives a better estimate than just taking the largest point."""
    Vm, d1 = first_derivative(V, pH)
    k = int(np.argmax(d1))
    k = min(max(k, 1), len(d1) - 2)
    a, b, _ = np.polyfit(Vm[k - 1:k + 2], d1[k - 1:k + 2], 2)
    return -b / (2 * a)


def endpoint_second_derivative(V, pH):
    """Linear interpolation of the + to - sign change of d2pH/dV2 nearest
    the steepest point."""
    Vm2, d2 = second_derivative(V, pH)
    Vm1, d1 = first_derivative(V, pH)
    v_peak = Vm1[np.argmax(d1)]
    crossings = np.where((d2[:-1] > 0) & (d2[1:] <= 0))[0]
    if len(crossings) == 0:
        raise ValueError("no sign change in the second derivative")
    j = crossings[np.argmin(np.abs(Vm2[crossings] - v_peak))]
    v1, v2, y1, y2 = Vm2[j], Vm2[j + 1], d2[j], d2[j + 1]
    return v1 - y1 * (v2 - v1) / (y2 - y1)


def gran_weak_acid(V, pH, window=(0.3, 0.9), Ve_guess=None):
    """Gran plot for a weak acid titrated with strong base.

    Before the end point, Henderson-Hasselbalch rearranges to
        Vb * 10^(-pH) = Ka * (Ve - Vb)
    so a plot of Vb*10^(-pH) against Vb is a straight line with
    x-intercept Ve and slope -Ka (activity effects ignored).
    Points between window[0]*Ve and window[1]*Ve are used.
    Returns (Ve, Ka, the x and y values used).
    """
    V, pH = np.asarray(V), np.asarray(pH)
    if Ve_guess is None:
        Ve_guess = endpoint_first_derivative(V, pH)
    m = (V > window[0] * Ve_guess) & (V < window[1] * Ve_guess)
    x, y = V[m], V[m] * 10.0 ** (-pH[m])
    slope, intercept = np.polyfit(x, y, 1)
    return -intercept / slope, -slope, x, y


# ---- pKa -----------------------------------------------------------------

def pka_half_equivalence(V, pH, Ve):
    """pH at Ve/2, interpolated. Equal to pKa when the acid is not too
    strong or too dilute."""
    return float(np.interp(Ve / 2, V, pH))


def fit_curve(V, pH, Va, Cb, Ca_guess, pKa_guess):
    """Least-squares fit of the charge-balance model to the whole curve.
    Free parameters: Ca (which fixes Ve) and pKa. Returns dict with
    values and 1-sigma uncertainties."""
    def model(v, Ca, pKa):
        return ph_weak_acid(v, Ca, Va, Cb, 10.0**(-pKa))

    p, cov = curve_fit(model, V, pH, p0=[Ca_guess, pKa_guess])
    err = np.sqrt(np.diag(cov))
    Ca, pKa = p
    return {
        "Ca": Ca, "Ca_err": err[0],
        "pKa": pKa, "pKa_err": err[1],
        "Ve": Ca * Va / Cb, "Ve_err": err[0] * Va / Cb,
    }
