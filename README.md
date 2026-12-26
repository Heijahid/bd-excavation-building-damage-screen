# Bangladesh Deep-Excavation Damage Screening for Neighbouring Buildings

**Live demo:** https://heijahid.github.io/bd-excavation-building-damage-screen/

Dhaka keeps digging deeper basements — two, three, four levels — on plots
where the neighbouring building may stand only a few metres from the
retaining wall, on shallow footings, in soft clay, with a high water
table that has to be pumped down to keep the excavation dry. Two things
then move the ground under that neighbour: the wall deflects inward and
the soil behind it settles in a trough, and dewatering raises effective
stress in the clay so it consolidates. The building does not care much
about uniform settlement; it cracks because one edge settles more than
the other and because the ground stretches horizontally.

This repository is a **screening-level, educational tool** that puts
numbers on that chain — wall deflection → settlement trough +
dewatering consolidation → differential settlement, angular distortion
and tensile strain → Burland-style damage category — and then asks the
practical follow-up questions: how uncertain is the category (Monte
Carlo), which mitigation buys the most risk reduction per lakh taka,
which input matters most (sensitivity), and which of several
neighbouring buildings should be monitored or protected first
(portfolio ranking). It follows the spirit of the classical literature
(Peck, 1969; Clough & O'Rourke, 1990; Burland & Wroth, 1974; Burland,
1995). It is **not a design method**.

## What it does

1. **Wall deflection** `δh,max = ratio × H`, with screening ratios by
   soil type and support system (assumptions table below).
2. **Maximum ground settlement** behind the wall
   `δv,max = 0.75 × δh,max` (stated, editable assumption).
3. **Settlement trough** — a spandrel-type profile, maximum at the wall
   and decaying to zero at the influence distance `D = kH`
   (k = 3 soft clay, 2 stiff clay / sand, Clough & O'Rourke style):

   `s(x) = δv,max · (1 − t)²(1 + t)`, `t = x/D`

   so `s(0) = δv,max`, `s(D) = 0`, monotone decreasing, steepest at the
   wall. The profile integral is `(5/12)·δv,max·D` (checked in tests).
4. **Dewatering consolidation** — drawdown decays exponentially from
   the wall, `drawdown(x) = drawdown_wall · exp(−x/(3H))` (stated
   length scale), and

   `s_dw(x) = mv · γw · drawdown(x) / 1000 · layer_thickness`

   with `mv` in m²/MN, `γw = 9.81 kN/m³`, so `γw·drawdown` is kPa and
   dividing by 1000 gives MN/m². This assumes the full drawdown acts
   over the whole compressible layer and consolidation completes — a
   long-term upper-bound screening assumption.
5. **Building response** — total settlement at the near and far edges
   (scaled by a foundation transmission factor: strip footing 1.00,
   raft 0.85, pile 0.35 — stated assumptions), differential settlement,
   angular distortion `β = differential / L`, horizontal tensile strain
   `εh` from the trough (horizontal displacement ≈ 0.6 × trough
   settlement, stated factor), and an indicative top-of-building offset
   `β × height` (3 m/storey assumed).
6. **Damage category 0–5** (Burland-style: negligible, very slight,
   slight, moderate, severe, very severe) from **both** β thresholds
   and limiting tensile strain thresholds, taking the worse; an
   existing-condition factor (> 1 poor/brittle, < 1 robust) scales both
   before categorising:

   | Boundary | β | εh |
   |---|---|---|
   | 0 \| 1 negligible/very slight | 1/1000 * | 0.025% * |
   | 1 \| 2 very slight/slight | 1/500 | 0.05% |
   | 2 \| 3 slight/moderate | 1/300 | 0.075% |
   | 3 \| 4 moderate/severe | 1/150 | 0.15% |
   | 4 \| 5 severe/very severe | 1/75 | 0.30% |

   \* Stated convention of this tool to separate categories 0 and 1;
   the remaining thresholds are the classical screening values.
7. **Monte Carlo** (seeded, reproducible within each implementation)
   over lognormal multipliers (median 1) on the wall-deflection ratio
   (σln = 0.45), trough width k (0.25), `mv` (0.50) and drawdown
   (0.35), giving P(category ≥ 2, slight or worse), P(category ≥ 3,
   moderate or worse), β percentiles and the category histogram.
8. **Mitigation ranking** — stiffer wall system, additional strut
   level, recharge wells, deeper cut-off toe, underpinning/micropiles,
   staged excavation with berm — each a stated reduction factor on wall
   deflection, drawdown and/or transmitted settlement, ranked by drop
   in P(moderate or worse) **per lakh taka** with editable indicative
   costs.
9. **Sensitivity** (one-at-a-time: H, x, support stiffness, drawdown,
   mv) and **portfolio ranking** of neighbouring buildings by
   `P(moderate+) × occupants × vulnerability`.

The browser demo (`index.html`, self-contained, no libraries) mirrors
the Python formulas exactly — verified numerically on the worked
example — with synthetic preset scenarios, editable inputs, KPI tiles,
an SVG cross-section (excavation, wall, struts, building, settlement
trough, drawn-down water table), a settlement-profile chart, a Monte
Carlo histogram, the mitigation table with editable costs, sensitivity
bars and the synthetic portfolio table.

## Assumptions (read this before quoting any number)

Wall-deflection ratios `δh,max/H` are **screening assumptions** chosen
to sit inside the broad bands discussed in the classical
excavation-movement literature — they are not measured statistics and
were not fitted to any site. Treat each central value as uncertain by
roughly a factor of two either way (the Monte Carlo does exactly that):

| Support system | Base ratio (stiff clay) | Soft clay (×1.6) | Sand (×0.8) |
|---|---|---|---|
| Sheet pile (flexible) | 0.0060 | 0.0096 | 0.0048 |
| Soldier pile + lagging | 0.0040 | 0.0064 | 0.0032 |
| Diaphragm wall (stiff) | 0.0020 | 0.0032 | 0.0016 |
| Top-down (slabs as struts) | 0.0012 | 0.0019 | 0.0010 |

Other stated assumptions: `δv,max = 0.75·δh,max`; trough shape and
`D = kH` as above; drawdown length scale `3H`; horizontal displacement
`0.6 ×` trough settlement; foundation transmission 1.00 / 0.85 / 0.35;
mitigation reduction factors (stiffer wall δh ×0.45, extra strut ×0.65,
recharge wells drawdown ×0.35, deeper cut-off δh ×0.80 and drawdown
×0.55, underpinning transmitted ×0.40, staged berm δh ×0.75 and
drawdown ×0.85); Monte Carlo lognormal spreads as above.

## Data honesty

- **All sample buildings are synthetic**
  (`sample_buildings_synthetic.csv`, labelled `SYN-B01` … `SYN-B12`).
  They are plausible teaching values, not surveys of real buildings,
  and no real place is represented.
- **Mitigation costs are indicative/synthetic placeholders** (lakh taka
  per neighbouring-building frontage) that exist only so the ranking
  arithmetic can be practised; they are not estimates for any real
  work. Edit them before drawing any conclusion.
- No soil parameter, drawdown, movement ratio or damage statistic in
  this repository comes from a field investigation or monitoring
  record. The worked example is an invented but representative Dhaka
  soft-clay scenario.

## Usage

```bash
python3 excavation.py            # worked example + MC + mitigations
                                 # + sensitivity + portfolio ranking
python3 -m unittest -v           # 25 tests
```

Or import it:

```python
import excavation as ex

a = ex.assess(excavation_depth=9.0, distance=3.0, building_length=12.0,
              storeys=4, foundation="shallow_strip", soil_type="soft_clay",
              support="soldier_pile", drawdown_wall=2.0,
              layer_thickness=6.0, mv=0.5, condition_factor=1.15)
print(a["category"], a["category_name"], 1 / a["beta"])  # 3 Moderate 275.5

mc = ex.monte_carlo(n=4000, seed=42, **ex.EXAMPLE)
print(mc["p_category_ge3"])      # P(moderate or worse)
```

Pure Python standard library; the demo is a single self-contained
`index.html` with no external libraries or CDN.

## Worked example (real output)

Synthetic scenario: 9 m basement excavation in soft clay, soldier-pile
wall, an older 4-storey building on strip footings 3 m from the wall,
2 m drawdown at the wall, 6 m compressible layer with
mv = 0.5 m²/MN, condition factor 1.15. The headline reading: about
91 mm settlement at the near edge against 47 mm at the far edge,
β ≈ 1/276 and εh ≈ 0.123% — **category 3 (moderate)** by both
criteria, with Monte Carlo P(moderate or worse) ≈ 93%. Underpinning
buys the largest risk drop per indicative lakh in this scenario,
because it acts on the whole transmitted movement (trough +
dewatering), while recharge wells alone barely help when wall movement
also contributes. Note the sensitivity subtlety: a deeper excavation
widens the trough (D = kH) and the drawdown zone, so absolute
settlement rises with H while the differential across a fixed building
need not.

```text
Bangladesh deep-excavation damage screening (neighbouring buildings)
==================================================================
Worked example (SYNTHETIC): 9 m basement excavation in soft
clay, soldier-pile wall, older 4-storey building on strip
footings 3 m from the wall, 2 m drawdown at the wall.

Wall deflection ratio delta_h/H = 0.0064  ->  delta_h_max = 58 mm
Max ground settlement s_max     = 43 mm (0.75 x delta_h_max, assumed)
Influence distance D = 3H       = 27 m
Settlement near / far edge      = 91 / 47 mm (trough 38/13 + dewatering 53/34 mm)
Differential settlement         = 44 mm over L = 12 m
Angular distortion beta         = 1/276
Horizontal tensile strain       = 0.123 %
Damage category                 = 3 (Moderate)  [beta: 3, strain: 3, condition factor 1.15]

Monte Carlo (n=4000, seed=42, lognormal multipliers):
  P(category >= 2, slight+)   = 99.4%
  P(category >= 3, moderate+) = 92.6%
  beta percentiles 5/50/95    = 1/508 / 1/257 / 1/136
  category histogram 0-5      = [0, 24, 271, 1783, 1644, 278]

Mitigations ranked by drop in P(moderate+) per lakh taka (baseline P = 92.3%; costs INDICATIVE/synthetic):
  1. Underpinning / micropiles to neighbour           P 29.8%  drop 62.6%  cost 95 lakh  drop/lakh 0.0066
  2. Staged excavation with berm                      P 81.4%  drop 10.9%  cost 22 lakh  drop/lakh 0.0050
  3. Additional strut level / smaller unsupported span P 76.2%  drop 16.1%  cost 35 lakh  drop/lakh 0.0046
  4. Stiffer wall system (e.g. diaphragm wall)        P 56.1%  drop 36.2%  cost 85 lakh  drop/lakh 0.0043
  5. Deeper cut-off wall toe                          P 81.2%  drop 11.2%  cost 60 lakh  drop/lakh 0.0019
  6. Recharge wells outside the wall                  P 88.9%  drop 3.4%  cost 28 lakh  drop/lakh 0.0012

One-at-a-time sensitivity (beta, category):
  Excavation depth H       H x 0.75 (6.8 m)                   1/261 (cat 3)   |   H x 1.25 (11.2 m)                  1/294 (cat 3)
  Distance x               x = 0.0 m                          1/266 (cat 3)   |   x = 8.0 m                          1/313 (cat 3)
  Support stiffness        Sheet pile (flexible)              1/215 (cat 4)   |   Diaphragm wall (stiff)             1/384 (cat 2)
  Drawdown at wall         1.0 m                              1/352 (cat 3)   |   3.0 m                              1/226 (cat 3)
  mv (compressibility)     0.25 m2/MN                         1/352 (cat 3)   |   0.75 m2/MN                         1/226 (cat 3)
  Note: a deeper excavation also widens the trough (D = kH) and
  the drawdown zone, so absolute settlement rises with H while
  the differential across a fixed building need not.

Portfolio ranking of SYNTHETIC neighbouring buildings (score = P(moderate+) x occupants x vulnerability):
   1. SYN-B12   P(moderate+) = 35.4%  occupants = 400  score = 184.3  category 2 (Slight), beta 1/411, s_near = 98 mm
   2. SYN-B01   P(moderate+) = 92.3%  occupants = 48  score = 57.6  category 3 (Moderate), beta 1/276, s_near = 91 mm
   3. SYN-B07   P(moderate+) = 7.0%  occupants = 650  score = 54.6  category 1 (Very slight), beta 1/630, s_near = 58 mm
   4. SYN-B10   P(moderate+) = 26.7%  occupants = 180  score = 48.1  category 2 (Slight), beta 1/447, s_near = 79 mm
   5. SYN-B03   P(moderate+) = 99.1%  occupants = 18  score = 25.0  category 4 (Severe), beta 1/207, s_near = 80 mm
   6. SYN-B05   P(moderate+) = 29.4%  occupants = 60  score = 19.4  category 2 (Slight), beta 1/674, s_near = 24 mm
   7. SYN-B08   P(moderate+) = 99.9%  occupants = 12  score = 18.0  category 4 (Severe), beta 1/151, s_near = 143 mm
   8. SYN-B09   P(moderate+) = 11.2%  occupants = 130  score = 13.1  category 1 (Very slight), beta 1/1028, s_near = 19 mm
   9. SYN-B02   P(moderate+) = 0.5%  occupants = 220  score = 1.0  category 0 (Negligible), beta 1/1040, s_near = 36 mm
  10. SYN-B04   P(moderate+) = 1.0%  occupants = 90  score = 0.9  category 1 (Very slight), beta 1/1746, s_near = 11 mm
  11. SYN-B11   P(moderate+) = 6.8%  occupants = 8  score = 0.5  category 1 (Very slight), beta 1/2042, s_near = 5 mm
  12. SYN-B06   P(moderate+) = 0.7%  occupants = 40  score = 0.3  category 0 (Negligible), beta 1/1726, s_near = 19 mm

Screening only: synthetic data, stated assumptions, indicative
costs. Not a substitute for site investigation, numerical
modelling, monitoring, or professional design review.
```

## Validation

The 25 unit tests (`test_excavation.py`) check, among other things:
trough endpoints `s(0) = δv,max` and `s(D) = 0`, monotonicity of the
trough profile, and its integral `(5/12)·δv,max·D`; a hand-checked
dewatering calculation (mv = 0.5, 2 m drawdown, 6 m layer →
0.05886 m); β and strain category boundaries including exact-boundary
behaviour; worse-of-two governing; condition factor direction;
settlement increasing with excavation depth; β decreasing with
distance; piled foundations transmitting less than shallow ones
(exactly the 0.35 factor); stiffer supports moving less; seeded Monte
Carlo reproducibility; every mitigation improving or holding
P(moderate+); and the portfolio priority formula and ranking order.
The JavaScript core in `index.html` was checked with `node --check`
and its deterministic worked-example outputs compared against Python
(identical to floating-point precision); Monte Carlo uses a different
RNG (mulberry32) so probabilities agree only statistically.

## Limitations

- Screening ratios, not analysis: no soil–structure interaction, no
  wall embedment/toe stability, no basal heave, no staged-construction
  sequence, no 3D corner effects (movements are usually smaller near
  excavation corners), no time rate of consolidation.
- The trough is a smooth spandrel idealisation; real profiles can be
  concave (maximum settlement away from the wall) for stiff walls with
  deep-seated movement.
- Dewatering settlement is a completed-consolidation upper bound and
  ignores recharge, cut-off leakage paths and layering.
- Damage categories are screening bands, not crack predictions for a
  specific building; structure type, openings, previous movement and
  repair history all matter and are compressed here into one condition
  factor.
- Costs and portfolio occupants/vulnerability are synthetic.

**Educational disclaimer:** this tool is for learning and first-pass
screening only. It is not a substitute for site investigation,
condition surveys, numerical modelling, an excavation support design,
monitoring with trigger levels, or review by a qualified geotechnical
and structural engineer. Do not use it to declare a real building safe
or unsafe.

## References (general)

- Peck, R. B. (1969). Deep excavations and tunnelling in soft ground.
  *Proceedings of the 7th International Conference on Soil Mechanics
  and Foundation Engineering*, Mexico City.
- Clough, G. W. & O'Rourke, T. D. (1990). Construction-induced
  movements of in-situ walls. *Proceedings of the ASCE Conference on
  Design and Performance of Earth Retaining Structures*, Cornell
  University.
- Burland, J. B. & Wroth, C. P. (1974). Settlement of buildings and
  associated damage. *Proceedings of the Conference on Settlement of
  Structures*, Cambridge.
- Burland, J. B. (1995). Assessment of risk of damage to buildings due
  to tunnelling and excavation. *Proceedings of the 1st International
  Conference on Earthquake Geotechnical Engineering*, Tokyo.

## License

MIT — see `LICENSE`.
