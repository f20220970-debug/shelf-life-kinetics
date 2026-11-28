"""Tests on data where the right answer is known by construction.

Stability maths is easy to get subtly wrong and hard to notice, because every
version of it produces a plausible number of months. So the fixtures here are
built from the rate laws with no noise, and the tests assert that the fitter
recovers what was put in.
"""

from __future__ import annotations

import math

import numpy as np
import pytest

from src import kinetics as k
from src.study import STUDIES, fit_study


def clean(order: int, rate: float, days=(0, 10, 20, 40, 60, 90)):
    t = np.array(days, dtype=float)
    if order == 0:
        c = 100.0 - rate * t
    elif order == 1:
        c = 100.0 * np.exp(-rate * t)
    else:
        c = 1.0 / (1.0 / 100.0 + rate * t)
    return t, c


# --- order and rate ----------------------------------------------------

@pytest.mark.parametrize("order,rate", [(0, 0.4), (1, 0.008), (2, 0.0002)])
def test_the_true_order_fits_essentially_perfectly(order, rate):
    t, c = clean(order, rate)
    fit = [f for f in k.fit_order(t, c) if f.order == order][0]
    assert fit.r2 > 0.9999


@pytest.mark.parametrize("order,rate", [(0, 0.4), (1, 0.008), (2, 0.0002)])
def test_the_rate_constant_is_recovered(order, rate):
    t, c = clean(order, rate)
    fit = [f for f in k.fit_order(t, c) if f.order == order][0]
    assert fit.k == pytest.approx(rate, rel=1e-6)


def test_a_wrong_order_leaves_curved_residuals():
    """R-squared stays high on the wrong order; the residual pattern is what
    gives it away."""
    t, c = clean(1, 0.012)
    zero = [f for f in k.fit_order(t, c) if f.order == 0][0]
    assert zero.r2 > 0.95
    assert zero.residual_pattern == "curved"


def test_order_is_chosen_from_the_most_degraded_arm():
    barely, _ = clean(1, 0.00005)
    t_hot, c_hot = clean(0, 0.6)
    t_cold, c_cold = clean(0, 0.002)
    order, why = k.choose_order([(t_cold, c_cold), (t_hot, c_hot)])
    assert order == 0
    assert "degraded" in why


def test_order_is_not_guessed_when_nothing_degraded():
    """At a few percent loss the three orders are the same straight line."""
    t, c = clean(1, 0.0003)
    order, why = k.choose_order([(t, c)])
    assert "not determinable" in why


# --- t90 ---------------------------------------------------------------

def test_t90_matches_the_closed_form_for_first_order():
    fit = k.Fit(1, 0.01, 1.0, "random")
    assert k.t90(fit) == pytest.approx(math.log(1 / 0.9) / 0.01, rel=1e-9)


def test_t90_matches_the_closed_form_for_zero_order():
    fit = k.Fit(0, 0.5, 1.0, "random")
    assert k.t90(fit) == pytest.approx(10.0 / 0.5, rel=1e-9)


def test_a_zero_rate_gives_an_infinite_shelf_life_not_a_crash():
    assert k.t90(k.Fit(1, 0.0, 1.0, "random")) == float("inf")


# --- Arrhenius ---------------------------------------------------------

def test_activation_energy_is_recovered_from_clean_rates():
    ea, k_ref, t_ref = 80.0, 0.001, 298.15
    temps = [25, 35, 45, 55]
    ks = [k_ref * math.exp(-ea * 1000 / k.R * (1 / (t + k.KELVIN) - 1 / t_ref))
          for t in temps]
    out = k.arrhenius(temps, ks)
    assert out.ea_kj_mol == pytest.approx(80.0, abs=0.2)
    assert out.r2 > 0.9999


def test_the_rate_at_25c_is_recovered():
    ea, k_ref = 70.0, 0.002
    temps = [25, 35, 45]
    ks = [k_ref * math.exp(-ea * 1000 / k.R
                           * (1 / (t + k.KELVIN) - 1 / 298.15)) for t in temps]
    assert k.arrhenius(temps, ks).k_at_25c == pytest.approx(k_ref, rel=1e-6)


def test_two_points_give_no_confidence_interval_rather_than_a_fake_one():
    out = k.arrhenius([25, 45], [0.001, 0.01])
    assert math.isnan(out.ea_ci95_kj_mol[0])


def test_an_exhausted_arm_is_dropped_instead_of_flattening_the_slope():
    t = np.array([0, 20, 40, 60, 80, 100], dtype=float)
    c = np.array([100.0, 60.0, 35.0, 20.0, 8.0, 2.0])
    _, _, dropped = k.usable(t, c)
    assert dropped == 2


# --- the diagnostic that matters ---------------------------------------

def test_a_single_mechanism_is_not_flagged():
    ea, k_ref = 70.0, 0.001
    temps = [25, 30, 35, 40, 45, 50]
    ks = [k_ref * math.exp(-ea * 1000 / k.R
                           * (1 / (t + k.KELVIN) - 1 / 298.15)) for t in temps]
    assert k.mechanism_check(temps, ks)["second_mechanism_suspected"] is False


def test_a_second_mechanism_above_40c_is_flagged():
    ea, k_ref = 70.0, 0.001
    temps = [25, 30, 35, 40, 45, 50]
    ks = []
    for t in temps:
        base = k_ref * math.exp(-ea * 1000 / k.R
                                * (1 / (t + k.KELVIN) - 1 / 298.15))
        if t >= 40:
            base += 0.004 * math.exp(-150_000 / k.R
                                     * (1 / (t + k.KELVIN) - 1 / 313.15))
        ks.append(base)
    out = k.mechanism_check(temps, ks)
    assert out["second_mechanism_suspected"] is True
    assert out["ea_all_arms"] > out["ea_cold_arms_only"]


def test_the_check_refuses_to_run_on_immeasurable_cold_arms():
    """A genuinely stable product loses a few percent at 25 C in six months,
    which is assay noise. Saying so beats emitting a confident wrong number."""
    temps = [25, 30, 35, 40, 45, 50]
    ks = [0.001 * (1.3 ** i) for i in range(6)]
    extents = [0.01, 0.02, 0.08, 0.2, 0.4, 0.6]
    out = k.mechanism_check(temps, ks, extents)
    assert out["checkable"] is False
    assert "assay noise" in out["note"]


def test_the_check_needs_at_least_four_temperatures():
    assert k.mechanism_check([25, 40, 50], [1e-3, 3e-3, 6e-3])["checkable"] is False


# --- the three studies end to end --------------------------------------

@pytest.mark.parametrize("name", list(STUDIES))
def test_each_study_recovers_its_true_reaction_order(name):
    assert fit_study(STUDIES[name])["order_correct"]


def test_the_honest_studies_recover_their_activation_energy():
    for name in ("Ascorbic acid serum", "Suspension, active settling"):
        r = fit_study(STUDIES[name])
        lo, hi = r["shelf_life"]["activation_energy_ci95"]
        assert lo <= r["true_ea_kj_mol"] <= hi, name


def test_the_emulsion_study_is_caught_by_the_mechanism_check():
    r = fit_study(STUDIES["Emulsion with a phase failure"])
    m = r["shelf_life"]["mechanism_check"]
    assert m["second_mechanism_suspected"] is True
    # and the full-range fit really is badly wrong about Ea
    assert m["ea_all_arms"] > r["true_ea_kj_mol"] * 1.25


def test_the_bent_plot_still_looks_good_on_r_squared():
    """The whole reason the cold-arm check has to exist."""
    r = fit_study(STUDIES["Emulsion with a phase failure"])
    assert r["shelf_life"]["mechanism_check"]["r2_all_arms"] > 0.98
