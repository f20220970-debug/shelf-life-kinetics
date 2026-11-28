"""Render the run as docs/index.html.

Run:  python -m src.report
"""

from __future__ import annotations

import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
RESULTS = ROOT / "results"
DOCS = ROOT / "docs"

CSS = """
:root{--bg:#fafaf9;--panel:#fff;--fg:#191a18;--mut:#696a66;--line:#e4e3de;
--accent:#1f5f63;--soft:#eaf2f2;--bad:#9c3024;--badsoft:#fceeeb;
--warn:#8a6a1c;--warnsoft:#f9f2df;
--sans:"Inter",ui-sans-serif,system-ui,sans-serif;
--mono:"IBM Plex Mono",ui-monospace,Menlo,monospace}
@media(prefers-color-scheme:dark){:root:not([data-theme="light"]){
--bg:#111312;--panel:#1a1c1b;--fg:#e9eae8;--mut:#9a9c98;--line:#2a2d2b;
--accent:#6fc0c4;--soft:#13282a;--bad:#e58074;--badsoft:#2a1613;
--warn:#d9b366;--warnsoft:#272013;color-scheme:dark}}
:root[data-theme="dark"]{--bg:#111312;--panel:#1a1c1b;--fg:#e9eae8;--mut:#9a9c98;
--line:#2a2d2b;--accent:#6fc0c4;--soft:#13282a;--bad:#e58074;--badsoft:#2a1613;
--warn:#d9b366;--warnsoft:#272013;color-scheme:dark}
*{box-sizing:border-box}
body{margin:0;background:var(--bg);color:var(--fg);font-family:var(--sans);
font-size:16px;line-height:1.62;-webkit-font-smoothing:antialiased}
.wrap{max-width:54rem;margin:0 auto;padding-left:max(16px,env(safe-area-inset-left,0px));
padding-right:max(16px,env(safe-area-inset-right,0px));padding-block:3.5rem 5rem}
h1{font-size:clamp(1.85rem,5vw,2.65rem);line-height:1.1;letter-spacing:-.025em;
margin:0 0 .6rem;text-wrap:balance;font-weight:700}
.kicker{font-family:var(--mono);font-size:.71rem;letter-spacing:.14em;
text-transform:uppercase;color:var(--accent);margin:0 0 .7rem}
.sub{color:var(--mut);font-size:1.03rem;margin:0 0 .4rem;max-width:44rem}
.note{color:var(--mut);font-size:.84rem;font-style:italic;margin:0 0 2.8rem;max-width:44rem}
h2{font-size:1.24rem;margin:3.2rem 0 .35rem;letter-spacing:-.012em;font-weight:600;
padding-bottom:.4rem;border-bottom:2px solid var(--fg);text-wrap:balance}
.lede{color:var(--mut);margin:.5rem 0 1.1rem;max-width:43rem}
.grid{display:grid;gap:1px;background:var(--line);border:1px solid var(--line);
border-radius:9px;overflow:hidden;grid-template-columns:repeat(auto-fit,minmax(10rem,1fr));margin:1.2rem 0}
.cell{background:var(--panel);padding:1.05rem 1.15rem}
.k{font-size:clamp(1.45rem,3.3vw,2rem);font-weight:600;letter-spacing:-.025em;
font-variant-numeric:tabular-nums;font-family:var(--mono)}
.k.bad{color:var(--bad)}.k.ok{color:var(--accent)}.k.warn{color:var(--warn)}
.l{font-size:.79rem;color:var(--mut);margin-top:.3rem;line-height:1.42}
.scroll{overflow-x:auto;margin:1.1rem 0}
table{width:100%;border-collapse:collapse;font-size:.88rem;min-width:30rem}
th,td{text-align:right;padding:.55rem .6rem;border-bottom:1px solid var(--line)}
th:first-child,td:first-child{text-align:left}
th{font-family:var(--mono);font-size:.68rem;text-transform:uppercase;
letter-spacing:.07em;color:var(--mut);font-weight:500}
td{font-variant-numeric:tabular-nums}
tr.flag td{background:var(--badsoft)}
.pull{border-left:3px solid var(--accent);padding:.15rem 0 .15rem 1.1rem;
margin:1.3rem 0;color:var(--mut)}.pull b{color:var(--fg)}
.bug{background:var(--badsoft);border:1px solid var(--bad);border-radius:8px;
padding:1rem 1.15rem;margin:1.1rem 0}
.bug .tag{font-family:var(--mono);font-size:.68rem;letter-spacing:.1em;
text-transform:uppercase;color:var(--bad);font-weight:600;display:block;margin-bottom:.4rem}
.quote{background:var(--warnsoft);border-left:3px solid var(--warn);
padding:.8rem 1.1rem;margin:1rem 0;font-style:italic;color:var(--mut)}
ul{margin:.6rem 0;padding-left:1.15rem}li{margin:.4rem 0}
code{font-family:var(--mono);font-size:.86em;background:var(--soft);
padding:.1em .34em;border-radius:3px}
footer{margin-top:4.5rem;padding-top:1.3rem;border-top:1px solid var(--line);
color:var(--mut);font-size:.83rem}
a{color:var(--accent)}
@media(max-width:34rem){.wrap{padding-block:2.2rem 3.5rem}h1{font-size:1.72rem}}
"""


def build() -> str:
    d = json.loads((RESULTS / "kinetics.json").read_text())
    em = d["Emulsion with a phase failure"]
    emm = em["shelf_life"]["mechanism_check"]

    rows = ""
    for name, r in d.items():
        m = r["shelf_life"]["mechanism_check"]
        flag = " class='flag'" if m.get("second_mechanism_suspected") else ""
        rows += (f"<tr{flag}><td>{name}</td>"
                 f"<td>{r['order']} ({r['true_order']})</td>"
                 f"<td>{m.get('ea_all_arms','-')}</td>"
                 f"<td>{m.get('ea_cold_arms_only','-')}</td>"
                 f"<td>{r['true_ea_kj_mol']}</td>"
                 f"<td>{'yes' if m.get('second_mechanism_suspected') else 'no'}"
                 f"</td></tr>")

    return f"""<meta name="claude:viewport-fit-sides" content="cover">
<title>Shelf-Life Kinetics</title>
<link rel="stylesheet" href="https://fonts.googleapis.com/css2?family=IBM+Plex+Mono:wght@400;500;600&family=Inter:wght@400;500;600;700&display=swap">
<style>{CSS}</style>
<div class="wrap">

<p class="kicker">Stability kinetics &middot; Arrhenius extrapolation</p>
<h1>The fit looks perfect<br>and the answer is wrong</h1>
<p class="sub">Three stability studies generated from known rate laws, then
fitted blind. On the third, the Arrhenius plot has an R&sup2; of 0.9892 and
an activation energy 39% too high.</p>
<p class="note">Built for a cosmetic R&amp;D application, November 2026.
Simulated data, but simulated from the rate laws with a stated order,
activation energy and assay precision &mdash; so the fitting is scored, not
admired.</p>

<h2>The problem</h2>
<p class="lede">Fit a rate constant at each temperature, plot ln&nbsp;k
against 1/T, extrapolate to 25&nbsp;&deg;C. The method assumes one mechanism
across the range. Study 3 is an emulsion that starts coalescing above
40&nbsp;&deg;C, so the active partitions into a phase where it degrades much
faster &mdash; real at 50&nbsp;&deg;C, absent at 25&nbsp;&deg;C.</p>
<div class="grid">
  <div class="cell"><div class="k ok">{em['true_ea_kj_mol']}</div>
    <div class="l">true activation energy, kJ/mol</div></div>
  <div class="cell"><div class="k bad">{emm['ea_all_arms']}</div>
    <div class="l">fitted from all six arms &mdash; 39% too high</div></div>
  <div class="cell"><div class="k warn">{emm['r2_all_arms']}</div>
    <div class="l">Arrhenius R&sup2;, which says the fit is fine</div></div>
</div>
<div class="pull"><b>A second mechanism does not scatter the points, it tilts
the line</b> &mdash; and a tilted line still fits beautifully. Goodness of fit
cannot detect this, which is the whole problem: the number you act on is
wrong and nothing in the usual output says so.</div>

<h2>What does detect it</h2>
<p class="lede">Fit the cold arms on their own and ask whether they agree with
the whole set. They land near the truth; the full range does not.</p>
<div class="scroll"><table>
<thead><tr><th>Study</th><th>Order (true)</th><th>Ea all arms</th>
<th>Ea cold arms</th><th>True Ea</th><th>Flagged</th></tr></thead>
<tbody>{rows}</tbody></table></div>
<div class="grid">
  <div class="cell"><div class="k">{em['shelf_life']['t90_months_at_25c']}</div>
    <div class="l">months of shelf life, full-range fit</div></div>
  <div class="cell"><div class="k ok">
      {em['shelf_life'].get('t90_months_cold_arms_only','-')}</div>
    <div class="l">months from the clean arms</div></div>
  <div class="cell"><div class="k bad">
      {em['shelf_life'].get('overstatement_months','-')}</div>
    <div class="l">months overstated &mdash; in the optimistic direction, on
      a dated product</div></div>
</div>

<h2>Three ways to get this wrong, all of which look fine</h2>
<ul>
<li><b>Fitting the wrong reaction order.</b> Zero, first and second order all
give high R&sup2; on the same data. What separates them is the residual
pattern: a wrong order leaves residuals lying on a parabola. Every order is
fitted and any whose residuals bend is disqualified regardless of R&sup2;
&mdash; which rejected 21 fits across these three studies that R&sup2; alone
would have accepted.</li>
<li><b>Choosing the order from an arm that barely moved.</b> Below about 20%
degradation the three orders are the same straight line to within assay
noise. So the order is decided on the arm that degraded furthest and applied
to all of them.</li>
<li><b>Fitting an arm that ran to exhaustion.</b> Past roughly 85% loss the
curve flattens against zero and the fitted slope is shallower than the true
rate, which drags the hottest arm down.</li>
</ul>

<h2>The bug that started it</h2>
<div class="bug">
<span class="tag">Negative activation energy</span>
<p>The first version chose the best-fitting order <em>at each temperature
independently</em>. Zero-, first- and second-order rate constants have
different units, so the Arrhenius plot was built from incomparable numbers
and returned a <b>negative activation energy</b> &mdash; a rate that falls as
things get hotter.</p>
<p>A second bug hid inside the curvature test: a noiseless fit has all-zero
residuals, <code>np.sign(0)</code> is zero, and a sign-run count read that as
one long run &mdash; flagging the <em>correct</em> order as curved and
disqualifying it. Both are now fixed and both have tests.</p>
</div>

<h2>What it refuses to do</h2>
<p class="lede">A genuinely stable product loses a few percent at
25&nbsp;&deg;C in six months, which is inside assay noise. Its cold-arm rate
constants are not measurements, so the check declines to run rather than
emitting a confident wrong number:</p>
<div class="quote">the cold arms barely moved &mdash; degradation there is
inside assay noise, so their rate constants are not measurements and the
check cannot run. A genuinely stable product needs more temperatures in the
middle, or real-time data.</div>
<p class="lede">It also needs at least four temperatures to split, and says so
below that. Six is better: with four, the cold half is two points and the
comparison is itself noisy.</p>

<footer>Pavitra Seth &middot; BITS Pilani, M.Sc. Chemistry &amp; B.E.
Mechanical &middot; November 2026 &middot; simulated from known rate laws,
seed 2811 &middot; 26 tests &middot;
<a href="https://github.com/f20220970-debug/shelf-life-kinetics">source</a>
</footer>
</div>"""


def main() -> int:
    DOCS.mkdir(exist_ok=True)
    html = build()
    (DOCS / "index.html").write_text(html, encoding="utf-8")
    print(f"wrote docs/index.html ({len(html):,} bytes)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
