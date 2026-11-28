"""Shelf life from stability data, and the point where the method stops working.

A stability study produces assay against time at several temperatures. Turning
that into a shelf life takes three steps, and each one can be got wrong
quietly:

  1. decide the reaction order, because fitting first-order to a zero-order
     loss gives a number that looks fine and is wrong
  2. fit a rate constant at each temperature
  3. extrapolate to 25 C through Arrhenius

Step 3 is the one that fails in the field. Arrhenius assumes a single
mechanism across the whole temperature range. Push an emulsion to 50 C and a
physical failure appears that does not exist at 25 C, the plot bends, and the
extrapolation is confidently wrong in the optimistic direction. This module
fits the line and then checks whether it should have.

Run:  python -m src.kinetics
"""

from __future__ import annotations

import json
import math
from dataclasses import dataclass
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
RESULTS = ROOT / "results"

R = 8.314462618          # J / mol K
KELVIN = 273.15
SHELF_LIMIT = 0.90       # t90: time to 90% of label claim


@dataclass
class Fit:
    order: int
    k: float                  # per day, in the units of that order
    r2: float
    residual_pattern: str     # "random" or "curved"


def _r2(y: np.ndarray, yhat: np.ndarray) -> float:
    ss_res = float(np.sum((y - yhat) ** 2))
    ss_tot = float(np.sum((y - y.mean()) ** 2))
    return 1.0 - ss_res / ss_tot if ss_tot else 0.0


def _curvature(resid: np.ndarray, scale: float = 1.0) -> str:
    """Fitting the wrong reaction order leaves residuals lying on a parabola.

    R-squared will not say so -- it stays high -- and a sign-run count is too
    blunt, because a convex misfit gives three runs and so does noise. So fit
    a quadratic to the residuals and ask whether its curvature is large next
    to the scatter around it.
    """
    n = len(resid)
    if n < 4:
        return "too few points"
    # A fit with essentially no residual is exact, not curved. Without this,
    # noiseless data gives all-zero residuals, np.sign returns zeros, and a
    # run count reads one long run -- flagging the correct order as wrong.
    if float(np.max(np.abs(resid))) <= 1e-9 * max(abs(scale), 1e-12):
        return "random"

    x = np.arange(n, dtype=float)
    a, b, c = np.polyfit(x, resid, 2)
    fitted = a * x ** 2 + b * x + c
    scatter = float(np.std(resid - fitted))
    bend = float(np.max(np.abs(fitted - fitted.mean())))
    if scatter <= 1e-12:
        return "curved" if abs(a) > 1e-12 else "random"
    return "curved" if bend > 2.0 * scatter else "random"


def fit_order(t: np.ndarray, c: np.ndarray) -> list[Fit]:
    """Fit zero, first and second order, and report all three."""
    out = []
    for order, transform in ((0, lambda x: x),
                             (1, np.log),
                             (2, lambda x: 1.0 / x)):
        y = transform(c)
        slope, intercept = np.polyfit(t, y, 1)
        yhat = slope * t + intercept
        resid = y - yhat
        k = -slope if order in (0, 1) else slope
        out.append(Fit(order, float(k), _r2(y, yhat),
                       _curvature(resid, float(np.ptp(y)))))
    return out


def best_order(t: np.ndarray, c: np.ndarray) -> Fit:
    """Highest R-squared, but a curved residual pattern disqualifies a fit
    however good its R-squared looks."""
    fits = fit_order(t, c)
    clean = [f for f in fits if f.residual_pattern != "curved"]
    return max(clean or fits, key=lambda f: f.r2)


EXHAUSTED_BELOW_PCT = 15.0


def usable(t: np.ndarray, c: np.ndarray) -> tuple[np.ndarray, np.ndarray, int]:
    """Drop timepoints where the assay has effectively bottomed out.

    Past about 85% loss the curve flattens against zero and the fitted slope
    is shallower than the true rate. On an Arrhenius plot that drags the
    hottest arm down and can invert the whole line, producing a negative
    activation energy from data that is perfectly good up to that point.
    """
    keep = c >= EXHAUSTED_BELOW_PCT
    if keep.sum() < 3:
        keep = np.zeros_like(c, dtype=bool)
        keep[:3] = True
    return t[keep], c[keep], int((~keep).sum())


def fit_fixed(t: np.ndarray, c: np.ndarray, order: int) -> Fit:
    """One order, fitted. Rate constants are only comparable across
    temperatures if the same order was used at every one of them -- fitting
    the best order per temperature produces an Arrhenius plot of mixed units
    and a negative activation energy."""
    t, c, _ = usable(t, c)
    return [f for f in fit_order(t, c) if f.order == order][0]


def extent_degraded(c: np.ndarray) -> float:
    """Fraction lost from the first timepoint to the last."""
    return float(1.0 - c[-1] / c[0]) if c[0] else 0.0


MIN_EXTENT_FOR_ORDER = 0.20


def choose_order(datasets: list[tuple[np.ndarray, np.ndarray]]) -> tuple[int, str]:
    """Pick the order from the dataset that degraded furthest.

    Reaction order cannot be read off a curve that has barely moved: at 10%
    loss, zero, first and second order are the same straight line to within
    assay noise. So the order is decided on the most degraded arm and then
    applied to all of them, and if nothing degraded far enough the function
    says so rather than guessing.
    """
    extents = [extent_degraded(c) for _, c in datasets]
    i = int(np.argmax(extents))
    if extents[i] < MIN_EXTENT_FOR_ORDER:
        return 1, (f"only {100*extents[i]:.0f}% degraded at the harshest "
                   f"condition; order is not determinable, first order "
                   f"assumed by convention")
    t, c = datasets[i]
    fit = best_order(t, c)
    return fit.order, (f"chosen on the arm that degraded "
                       f"{100*extents[i]:.0f}%, R2 {fit.r2:.4f}")


def t90(fit: Fit, c0: float = 100.0) -> float:
    """Days until the assay reaches 90% of its starting value."""
    target = c0 * SHELF_LIMIT
    if fit.k <= 0:
        return float("inf")
    if fit.order == 0:
        return (c0 - target) / fit.k
    if fit.order == 1:
        return math.log(c0 / target) / fit.k
    return (1.0 / target - 1.0 / c0) / fit.k


@dataclass
class Arrhenius:
    ea_kj_mol: float
    ea_ci95_kj_mol: tuple[float, float]
    ln_a: float
    r2: float
    k_at_25c: float
    linear: bool
    note: str


def arrhenius(temps_c: list[float], ks: list[float]) -> Arrhenius:
    """ln k against 1/T. The slope is -Ea/R."""
    inv_t = np.array([1.0 / (c + KELVIN) for c in temps_c])
    ln_k = np.log(np.array(ks))
    n = len(inv_t)

    slope, intercept = np.polyfit(inv_t, ln_k, 1)
    yhat = slope * inv_t + intercept
    r2 = _r2(ln_k, yhat)

    # Standard error of the slope, so Ea carries an interval rather than a
    # single decimal place that invites false confidence.
    resid = ln_k - yhat
    dof = n - 2
    if dof <= 0:
        # Two points define a line exactly; there is no residual to estimate
        # scatter from, so the slope gets no confidence interval.
        ea_exact = -slope * R / 1000.0
        return Arrhenius(round(ea_exact, 1), (float("nan"), float("nan")),
                         float(intercept), 1.0,
                         math.exp(slope * (1.0 / (25.0 + KELVIN)) + intercept),
                         True, "two points: exact fit, no interval")
    s_err = math.sqrt(float(np.sum(resid ** 2)) / dof)
    sxx = float(np.sum((inv_t - inv_t.mean()) ** 2))
    se_slope = s_err / math.sqrt(sxx) if sxx else float("inf")
    t_crit = {1: 12.71, 2: 4.303, 3: 3.182, 4: 2.776, 5: 2.571}.get(dof, 2.45)

    ea = -slope * R / 1000.0
    half = t_crit * se_slope * R / 1000.0
    k25 = math.exp(slope * (1.0 / (25.0 + KELVIN)) + intercept)

    linear = r2 >= 0.98 or n < 3
    note = ("single mechanism is a reasonable assumption over this range"
            if linear else
            "the plot bends: a second mechanism appears at the high end, so "
            "extrapolating the whole line to 25 C overstates shelf life")
    return Arrhenius(round(ea, 1), (round(ea - half, 1), round(ea + half, 1)),
                     float(intercept), round(r2, 4), k25, linear, note)


MEASURABLE_EXTENT = 0.05   # below this, the rate is assay noise


def mechanism_check(temps_c: list[float], ks: list[float],
                    extents: list[float] | None = None) -> dict:
    """Does the Arrhenius line hold at the cold end, or only on average?

    R-squared will not answer this. A second mechanism switching on at the
    top of the range still leaves a line that fits beautifully -- it is just
    the wrong line, tilted to a steeper activation energy, and it extrapolates
    to a shelf life that is too long. The only way to see it from the data is
    to fit the cold arms on their own and ask whether they agree with the
    whole set.
    """
    if len(temps_c) < 4:
        return {"checkable": False,
                "note": "needs at least 4 temperatures to split"}

    order = np.argsort(temps_c)
    t_sorted = [temps_c[i] for i in order]
    k_sorted = [ks[i] for i in order]
    if extents is not None:
        e_sorted = [extents[i] for i in order]
        n_measurable = sum(1 for e in e_sorted if e >= MEASURABLE_EXTENT)
        if n_measurable < len(e_sorted):
            cold_ok = all(e >= MEASURABLE_EXTENT
                          for e in e_sorted[:max(2, len(e_sorted) // 2)])
            if not cold_ok:
                return {
                    "checkable": False,
                    "note": ("the cold arms barely moved -- degradation there "
                             "is inside assay noise, so their rate constants "
                             "are not measurements and the check cannot run. "
                             "A genuinely stable product needs more "
                             "temperatures in the middle, or real-time data."),
                    "cold_arm_extents_pct": [round(100 * e, 1)
                                             for e in e_sorted[:2]],
                }
    # Keep the coldest half. Dropping only the top arm is not enough: a
    # mechanism with an onset at 40 C contaminates the 40 C arm too, and the
    # check then compares two contaminated fits and finds no disagreement.
    n_cold = max(2, len(t_sorted) // 2)

    full = arrhenius(t_sorted, k_sorted)
    cold = arrhenius(t_sorted[:n_cold], k_sorted[:n_cold])

    gap = abs(full.ea_kj_mol - cold.ea_kj_mol)
    rel = gap / cold.ea_kj_mol if cold.ea_kj_mol else float("inf")
    disagrees = rel > 0.15

    # What each one says the shelf life is, which is the number people act on.
    k25_full, k25_cold = full.k_at_25c, cold.k_at_25c
    return {
        "checkable": True,
        "ea_all_arms": full.ea_kj_mol,
        "ea_cold_arms_only": cold.ea_kj_mol,
        "cold_arms_used_c": t_sorted[:n_cold],
        "relative_gap": round(rel, 3),
        "r2_all_arms": full.r2,
        "second_mechanism_suspected": bool(disagrees),
        "k25_ratio_cold_over_full": round(k25_cold / k25_full, 3)
            if k25_full else None,
        "note": ("the hottest arm disagrees with the cold ones: a second "
                 "mechanism is active up there, so the full-range fit "
                 "overstates shelf life at 25 C"
                 if disagrees else
                 "cold arms agree with the full range; one mechanism is a "
                 "reasonable assumption"),
    }


def shelf_life_days(temps_c: list[float], ks: list[float], order: int,
                    c0: float = 100.0,
                    extents: list[float] | None = None) -> dict:
    a = arrhenius(temps_c, ks)
    projected = Fit(order, a.k_at_25c, a.r2, "random")
    days = t90(projected, c0)
    mech = mechanism_check(temps_c, ks, extents)
    out_extra = {}
    if mech.get("second_mechanism_suspected"):
        # Re-do the projection on the cold arms alone, which is the honest one.
        cold_n = len(mech["cold_arms_used_c"])
        order_c = np.argsort(temps_c)
        cold = arrhenius([temps_c[i] for i in order_c][:cold_n],
                         [ks[i] for i in order_c][:cold_n])
        cold_days = t90(Fit(order, cold.k_at_25c, cold.r2, "random"), c0)
        out_extra = {
            "t90_months_cold_arms_only": round(cold_days / 30.44, 1),
            "overstatement_months": round((days - cold_days) / 30.44, 1),
        }

    return {
        "mechanism_check": mech,
        **out_extra,
        "activation_energy_kj_mol": a.ea_kj_mol,
        "activation_energy_ci95": list(a.ea_ci95_kj_mol),
        "arrhenius_r2": a.r2,
        "arrhenius_linear": a.linear,
        "arrhenius_note": a.note,
        "k_at_25c_per_day": a.k_at_25c,
        "t90_days_at_25c": round(days, 1),
        "t90_months_at_25c": round(days / 30.44, 1),
        "reaction_order": order,
    }


def main() -> int:
    from .study import STUDIES, fit_study
    RESULTS.mkdir(exist_ok=True)
    out = {name: fit_study(s) for name, s in STUDIES.items()}
    (RESULTS / "kinetics.json").write_text(json.dumps(out, indent=2))

    for name, r in out.items():
        sl = r["shelf_life"]
        flag = "" if sl["arrhenius_linear"] else "   <-- extrapolation unsafe"
        print(f"\n{name}")
        print(f"  order {r['order']} chosen "
              f"(R2 {r['order_r2']:.4f}; "
              f"{r['orders_rejected_for_curvature']} rejected for curvature)")
        print(f"  Ea {sl['activation_energy_kj_mol']} kJ/mol "
              f"(95% CI {sl['activation_energy_ci95'][0]} to "
              f"{sl['activation_energy_ci95'][1]}), "
              f"Arrhenius R2 {sl['arrhenius_r2']}{flag}")
        print(f"  t90 at 25 C: {sl['t90_months_at_25c']} months")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
