"""Three stability studies, generated from known kinetics.

Simulated, because no brand publishes its stability data. But simulated from
the rate laws rather than from a curve that looks about right, which means
the true answer is known and the fitting can be scored instead of admired.

Each study is built with a stated order, a stated activation energy and a
stated assay precision, then handed to the fitter blind. Study 3 is the one
that matters: it is built with two mechanisms, a chemical one that dominates
at low temperature and a second that switches on above 40 C. The Arrhenius
plot bends, and anyone extrapolating the whole line to 25 C gets a shelf life
that is too long.

Run:  python -m src.study
"""

from __future__ import annotations

import json
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from .kinetics import (KELVIN, R, choose_order, extent_degraded, fit_fixed,
                       fit_order, shelf_life_days)

ROOT = Path(__file__).resolve().parent.parent
RESULTS = ROOT / "results"
SEED = 2811


@dataclass
class Study:
    name: str
    active: str
    true_order: int
    true_ea_kj_mol: float
    k_ref_per_day: float          # at 25 C
    temps_c: tuple[float, ...]
    days: tuple[int, ...]
    assay_cv_pct: float = 1.2     # realistic HPLC repeatability
    second_mechanism: dict | None = None
    note: str = ""


STUDIES: dict[str, Study] = {}


def add(s: Study) -> None:
    STUDIES[s.name] = s


add(Study(
    name="Ascorbic acid serum",
    active="Ascorbic Acid",
    true_order=1,
    true_ea_kj_mol=65.0,
    k_ref_per_day=0.0022,
    temps_c=(25, 30, 35, 40, 45, 50),
    days=(0, 14, 28, 56, 84),
    note=("Oxidation is first order in ascorbic acid while oxygen is in "
          "excess, which it is in a part-filled bottle."),
))

add(Study(
    name="Suspension, active settling",
    active="Azelaic Acid",
    true_order=0,
    true_ea_kj_mol=42.0,
    k_ref_per_day=0.0015,
    temps_c=(25, 30, 35, 40, 45, 50),
    days=(0, 14, 28, 56, 84),
    note=("Loss from a saturated suspension is zero order: the dissolved "
          "concentration is held constant by the solid reservoir, so fitting "
          "first order here is the classic error."),
))

add(Study(
    name="Emulsion with a phase failure",
    active="Retinol",
    true_order=1,
    true_ea_kj_mol=70.0,
    k_ref_per_day=0.00057,
    temps_c=(25, 30, 35, 40, 45, 50),
    days=(0, 28, 56, 90, 120, 180),
    second_mechanism={"onset_c": 40.0, "extra_ea_kj_mol": 150.0,
                      "k_extra_at_onset": 0.0009},
    note=("A stabilised retinol emulsion, about 6 months of shelf life, so "
          "the accelerated arm has to run 6 months before "
          "enough has degraded to fit anything. Above 40 C the emulsion "
          "begins to coalesce and the active partitions into a phase where "
          "it degrades far faster -- real at 50 C, absent at 25 C."),
))


def _k_true(s: Study, temp_c: float) -> float:
    """Arrhenius from the stated Ea, plus the second mechanism where it
    applies."""
    t_ref, t = 25.0 + KELVIN, temp_c + KELVIN
    k = s.k_ref_per_day * np.exp(
        -s.true_ea_kj_mol * 1000.0 / R * (1.0 / t - 1.0 / t_ref))
    if s.second_mechanism and temp_c >= s.second_mechanism["onset_c"]:
        m = s.second_mechanism
        t_on = m["onset_c"] + KELVIN
        k += m["k_extra_at_onset"] * np.exp(
            -m["extra_ea_kj_mol"] * 1000.0 / R * (1.0 / t - 1.0 / t_on))
    return float(k)


def generate(s: Study, seed: int = SEED) -> dict[float, tuple[np.ndarray, np.ndarray]]:
    """Assay against time at each temperature, with realistic noise."""
    rng = np.random.default_rng(seed + len(s.name))
    out = {}
    for temp in s.temps_c:
        k = _k_true(s, temp)
        t = np.array(s.days, dtype=float)
        if s.true_order == 0:
            c = 100.0 - k * 100.0 * t
        elif s.true_order == 1:
            c = 100.0 * np.exp(-k * t)
        else:
            c = 1.0 / (1.0 / 100.0 + k * t)
        c = np.maximum(c, 1.0)
        c = c * (1.0 + rng.normal(0, s.assay_cv_pct / 100.0, len(t)))
        out[temp] = (t, c)
    return out


def fit_study(s: Study, seed: int = SEED) -> dict:
    data = generate(s, seed)
    datasets = [data[temp] for temp in s.temps_c]
    chosen_order, order_reason = choose_order(datasets)

    per_temp, ks = {}, []
    for temp in s.temps_c:
        t, c = data[temp]
        fit = fit_fixed(t, c, chosen_order)
        ks.append(fit.k)
        per_temp[str(temp)] = {
            "k_per_day": fit.k,
            "r2": round(fit.r2, 5),
            "k_true": round(_k_true(s, temp), 8),
            "pct_degraded": round(100 * extent_degraded(c), 1),
            "all_orders": [{"order": f.order, "r2": round(f.r2, 5),
                            "residuals": f.residual_pattern}
                           for f in fit_order(t, c)],
        }

    rejected = sum(1 for v in per_temp.values()
                   for f in v["all_orders"] if f["residuals"] == "curved")
    extents = [extent_degraded(data[t][1]) for t in s.temps_c]
    sl = shelf_life_days(list(s.temps_c), ks, chosen_order, extents=extents)

    # What the fit would have said if it never questioned Arrhenius.
    return {
        "active": s.active,
        "note": s.note,
        "true_order": s.true_order,
        "order": chosen_order,
        "order_correct": chosen_order == s.true_order,
        "order_r2": per_temp[str(s.temps_c[-1])]["r2"],
        "order_reason": order_reason,
        "orders_rejected_for_curvature": rejected,
        "true_ea_kj_mol": s.true_ea_kj_mol,
        "per_temperature": per_temp,
        "shelf_life": sl,
        "has_second_mechanism": s.second_mechanism is not None,
    }


def main() -> int:
    RESULTS.mkdir(exist_ok=True)
    out = {name: fit_study(s) for name, s in STUDIES.items()}
    (RESULTS / "studies.json").write_text(json.dumps(out, indent=2))
    for name, r in out.items():
        ok = "yes" if r["order_correct"] else "NO"
        print(f"{name:34} order {r['order']} (true {r['true_order']}, "
              f"correct: {ok}), Ea {r['shelf_life']['activation_energy_kj_mol']} "
              f"vs true {r['true_ea_kj_mol']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
