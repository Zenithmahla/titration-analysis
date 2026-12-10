"""
Analyse a pH-vs-volume CSV (two columns: volume in mL, pH).

usage:
    python analyse.py data/acetic_acid_simulated.csv --Va 25 --Cb 0.1
"""

import argparse

import numpy as np
import matplotlib.pyplot as plt

import titration as t

plt.rcParams.update({"font.size": 10, "figure.dpi": 130})


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("csv")
    ap.add_argument("--Va", type=float, required=True, help="analyte volume, mL")
    ap.add_argument("--Cb", type=float, required=True, help="titrant conc., M")
    ap.add_argument("--out", default="figures/analysis.png")
    args = ap.parse_args()

    V, pH = np.loadtxt(args.csv, delimiter=",", skiprows=1, unpack=True)

    ve1 = t.endpoint_first_derivative(V, pH)
    ve2 = t.endpoint_second_derivative(V, pH)
    ve_g, ka_g, gx, gy = t.gran_weak_acid(V, pH, Ve_guess=ve1)
    pka_half = t.pka_half_equivalence(V, pH, ve1)
    fit = t.fit_curve(V, pH, args.Va, args.Cb,
                      Ca_guess=args.Cb * ve1 / args.Va, pKa_guess=pka_half)

    print(f"{'method':<22}{'Ve / mL':>10}{'pKa':>8}")
    print(f"{'1st derivative':<22}{ve1:>10.3f}{'':>8}")
    print(f"{'2nd derivative':<22}{ve2:>10.3f}{'':>8}")
    print(f"{'Gran plot':<22}{ve_g:>10.3f}{-np.log10(ka_g):>8.2f}")
    print(f"{'half-equivalence':<22}{'':>10}{pka_half:>8.2f}")
    print(f"{'full curve fit':<22}{fit['Ve']:>10.3f}{fit['pKa']:>8.2f}"
          f"   (+/- {fit['Ve_err']:.4f} mL, +/- {fit['pKa_err']:.3f})")
    print(f"\nanalyte concentration from fit: {fit['Ca']:.4f} M")

    # ---- figure
    fig, ax = plt.subplots(2, 2, figsize=(9, 7))

    Vs = np.linspace(0, V.max(), 400)
    ax[0, 0].plot(V, pH, "o", ms=3, label="data")
    ax[0, 0].plot(Vs, t.ph_weak_acid(Vs, fit["Ca"], args.Va, args.Cb, 10**-fit["pKa"]),
                  lw=1, label="fit")
    ax[0, 0].axvline(fit["Ve"], ls="--", color="0.5", lw=0.8)
    ax[0, 0].set(xlabel="V NaOH / mL", ylabel="pH", title="Titration curve")
    ax[0, 0].legend()

    Vm, d1 = t.first_derivative(V, pH)
    ax[0, 1].plot(Vm, d1, "o-", ms=3)
    ax[0, 1].axvline(ve1, ls="--", color="0.5", lw=0.8)
    ax[0, 1].set(xlabel="V / mL", ylabel="dpH/dV", title=f"1st derivative, Ve = {ve1:.2f} mL",
                 xlim=(ve1 - 3, ve1 + 3))

    Vm2, d2 = t.second_derivative(V, pH)
    ax[1, 0].plot(Vm2, d2, "o-", ms=3)
    ax[1, 0].axhline(0, color="k", lw=0.6)
    ax[1, 0].axvline(ve2, ls="--", color="0.5", lw=0.8)
    ax[1, 0].set(xlabel="V / mL", ylabel="d²pH/dV²", title=f"2nd derivative, Ve = {ve2:.2f} mL",
                 xlim=(ve1 - 1.5, ve1 + 1.5))

    xs = np.linspace(gx.min(), ve_g, 50)
    ax[1, 1].plot(gx, gy * 1e5, "o", ms=4)
    ax[1, 1].plot(xs, -ka_g * (xs - ve_g) * 1e5, lw=1)
    ax[1, 1].set(xlabel="V / mL", ylabel="V·10⁻ᵖᴴ  (×10⁵)",
                 title=f"Gran plot, Ve = {ve_g:.2f} mL")
    ax[1, 1].set_ylim(bottom=0)

    fig.tight_layout()
    fig.savefig(args.out)
    print(f"figure saved to {args.out}")


if __name__ == "__main__":
    main()
