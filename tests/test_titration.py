import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
import titration as t


def test_strong_acid_equivalence_is_neutral():
    # HCl vs NaOH, 25 mL of 0.1 M with 0.1 M -> pH 7 at 25 mL
    pH = t.ph_weak_acid(25.0, 0.1, 25.0, 0.1, Ka=1e6)
    assert abs(pH[0] - 7.0) < 0.01


def test_strong_acid_start():
    pH = t.ph_weak_acid(0.0, 0.1, 25.0, 0.1, Ka=1e6)
    assert abs(pH[0] - 1.0) < 0.01


def test_weak_acid_start_textbook():
    # 0.1 M acetic acid: pH ~ 2.88
    pH = t.ph_weak_acid(0.0, 0.1, 25.0, 0.1, Ka=10**-4.76)
    assert abs(pH[0] - 2.88) < 0.02


def test_half_equivalence_equals_pka():
    pH = t.ph_weak_acid(12.5, 0.1, 25.0, 0.1, Ka=10**-4.76)
    assert abs(pH[0] - 4.76) < 0.02


def test_endpoints_on_clean_data():
    V = np.concatenate([np.arange(0, 24, 0.5), np.arange(24, 26, 0.05), np.arange(26, 30, 0.5)])
    pH = t.ph_weak_acid(V, 0.1, 25.0, 0.1, Ka=10**-4.76)
    assert abs(t.endpoint_first_derivative(V, pH) - 25.0) < 0.05
    assert abs(t.endpoint_second_derivative(V, pH) - 25.0) < 0.05
    ve, ka, _, _ = t.gran_weak_acid(V, pH)
    assert abs(ve - 25.0) < 0.1
    assert abs(-np.log10(ka) - 4.76) < 0.05


def test_curve_fit_recovers_parameters():
    rng = np.random.default_rng(0)
    V = np.linspace(0, 30, 60)
    pH = t.ph_weak_acid(V, 0.08, 25.0, 0.1, Ka=10**-4.2) + rng.normal(0, 0.01, V.size)
    fit = t.fit_curve(V, pH, 25.0, 0.1, Ca_guess=0.1, pKa_guess=5.0)
    assert abs(fit["Ve"] - 20.0) < 0.1
    assert abs(fit["pKa"] - 4.2) < 0.05
