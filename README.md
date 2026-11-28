# Shelf-life kinetics

Turning stability data into a shelf life, and finding the point where the
standard method quietly stops working.

**Built for a cosmetic R&D application, November 2026.** The studies are
simulated — no brand publishes stability data — but simulated *from the rate
laws*, with a stated reaction order, activation energy and assay precision,
then handed to the fitter blind. The true answer is known, so the fitting is
scored rather than admired.

---

## The finding

A stability study gives assay against time at several temperatures. You fit a
rate constant at each, plot ln k against 1/T, and extrapolate to 25 °C. The
method assumes **one mechanism across the whole temperature range**.

Study 3 breaks that assumption: an emulsion that starts coalescing above
40 °C, so the active partitions into a phase where it degrades much faster.
Real at 50 °C, absent at 25 °C.

| | |
|---|---|
| True activation energy | **70.0 kJ/mol** |
| Fitted from all six arms | **97.6 kJ/mol** — 39% too high |
| Arrhenius R² | **0.9892** |

**R² says the fit is fine. It isn't.** A second mechanism at the hot end
doesn't scatter the points, it *tilts the line* — and a tilted line still fits
beautifully. Goodness of fit cannot detect this, which is the whole problem:
the number you act on is wrong and nothing in the usual output says so.

The only way to see it from the data is to fit the cold arms alone and ask
whether they agree:

| Study | Ea, all arms | Ea, cold arms | True | Flagged |
|---|---|---|---|---|
| Ascorbic acid serum | 66.0 | 63.4 | 65.0 | no |
| Suspension, zero order | 43.9 | 50.1 | 42.0 | no |
| **Emulsion, phase failure** | **97.6** | **78.1** | **70.0** | **yes** |

The cold arms land near the truth; the full range doesn't. Shelf life comes
out at 7.4 months where the clean arms say 6.7 — overstated by about 10%, in
the optimistic direction, on a dated product.

## Three ways to get this wrong, all of which look fine

**1. Fitting the wrong reaction order.** Zero, first and second order all
produce high R² on the same data. What separates them is the *residual
pattern*: the wrong order leaves residuals lying on a parabola. Each order is
fitted and any whose residuals bend is disqualified regardless of R². Across
the three studies that rejected 21 order-fits that R² alone would have
accepted.

**2. Choosing the order from an arm that barely moved.** Below about 20%
degradation the three orders are the same straight line to within assay
noise. The order is therefore decided on the arm that degraded furthest and
then applied to all of them — fitting the best order *per temperature* gives
rate constants in different units, and an Arrhenius plot built from those
returns a **negative activation energy**. That was the first bug here.

**3. Fitting an arm that ran to exhaustion.** Past roughly 85% loss the curve
flattens against zero and the fitted slope is shallower than the true rate.
On the Arrhenius plot that drags the hottest arm down and can invert the
whole line. Those timepoints are dropped, and the count is reported.

## What it refuses to do

A genuinely stable product loses a few percent at 25 °C in six months, which
is inside assay noise. Its cold-arm rate constants are not measurements. The
check detects that case and **declines to run** rather than emitting a
confident wrong number:

> *the cold arms barely moved — degradation there is inside assay noise, so
> their rate constants are not measurements and the check cannot run. A
> genuinely stable product needs more temperatures in the middle, or
> real-time data.*

It also needs at least four temperatures to split, and says so below that.
Six is better: with four, the cold half is only two points and the comparison
is itself noisy.

## Layout

```
src/kinetics.py   order fitting, residual curvature, Arrhenius, t90,
                  the cold-arm mechanism check
src/study.py      three studies generated from known rate laws
tests/            26 tests, mostly on data where the answer is known exactly
```

## Running it

```bash
pip install -r requirements.txt
python -m src.study       # order recovery against truth
python -m src.kinetics    # shelf life, Ea with CI, mechanism check
pytest -q
```

Every number above comes out of that sequence on seed 2811.
