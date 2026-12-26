#!/usr/bin/env python3
"""
Bangladesh deep-excavation damage screening for neighbouring buildings.

Screening-level, educational tool for a common Dhaka problem: a deep
basement excavation (soft clay, high water table, dewatering) dug a few
metres from an existing building. It combines, in the spirit of the
classical literature (Peck, 1969; Clough & O'Rourke, 1990; Burland &
Wroth, 1974; Burland, 1995 -- see README):

  1. Wall deflection  delta_h_max = ratio * H, with screening ratios by
     soil type and support system (stated assumptions, with ranges --
     NOT measured statistics).
  2. Maximum ground settlement behind the wall
     delta_v_max = 0.75 * delta_h_max (stated, editable assumption).
  3. A spandrel-type settlement trough decaying to zero at the influence
     distance D = k * H (k = 3 soft clay, 2 stiff clay / sand).
  4. Dewatering consolidation settlement
     s_dw(x) = mv * gamma_w * drawdown(x) * layer thickness,
     with drawdown decaying exponentially away from the wall.
  5. Building response: settlement at near/far edges, differential
     settlement, angular distortion beta = differential / L, and a
     horizontal (tensile) strain estimate from the trough.
  6. Burland-style damage category 0-5 from beta thresholds AND
     limiting tensile strain thresholds, taking the worse of the two.
  7. Seeded Monte Carlo (lognormal multipliers) giving
     P(category >= 2), P(category >= 3, moderate or worse) and beta
     percentiles.
  8. Mitigation ranking by reduction in P(moderate or worse) per lakh
     taka, with INDICATIVE/synthetic editable costs.
  9. One-at-a-time sensitivity and a synthetic portfolio ranking of
     neighbouring buildings by P(moderate+) x occupants x vulnerability.

All bundled sample buildings are SYNTHETIC. This is a screening and
teaching aid only -- not a design method and not a substitute for site
investigation, numerical modelling, monitoring, or review by a qualified
geotechnical/structural engineer.

Pure standard library. Run:  python3 excavation.py
"""

import csv
import math
import os
import random
import statistics

GAMMA_W = 9.81  # kN/m3, unit weight of water

# ----------------------------------------------------------------------
# Stated screening assumptions (see README "Assumptions" table).
# These are order-of-magnitude teaching values chosen to sit inside the
# broad bands reported in the classical excavation-movement literature;
# they are NOT fitted to, or measured on, any real site.
# ----------------------------------------------------------------------

# Influence-distance factor: trough reaches zero at D = k * H.
# (Clough & O'Rourke style: wider trough in soft clay.)
SOIL_K = {
    "soft_clay": 3.0,
    "stiff_clay": 2.0,
    "sand": 2.0,
}

SOIL_LABELS = {
    "soft_clay": "Soft clay",
    "stiff_clay": "Stiff clay",
    "sand": "Sand",
}

# Soil multiplier on the base wall-deflection ratio.
SOIL_RATIO_MULTIPLIER = {
    "soft_clay": 1.6,
    "stiff_clay": 1.0,
    "sand": 0.8,
}

# Base wall-deflection ratio delta_h_max / H by support system
# (stiff-clay reference; multiplied by the soil factor above).
SUPPORT_BASE_RATIO = {
    "sheet_pile": 0.0060,      # flexible
    "soldier_pile": 0.0040,
    "diaphragm_wall": 0.0020,  # stiff
    "top_down": 0.0012,        # stiffest (permanent slabs as struts)
}

SUPPORT_LABELS = {
    "sheet_pile": "Sheet pile (flexible)",
    "soldier_pile": "Soldier pile + lagging",
    "diaphragm_wall": "Diaphragm wall (stiff)",
    "top_down": "Top-down (slabs as struts)",
}

# Fraction of ground settlement transmitted to the building.
# Piles founded below the moving zone pick up much less movement;
# a raft bridges a little. Stated assumptions, editable in code.
FOUNDATION_TRANSMISSION = {
    "shallow_strip": 1.00,
    "raft": 0.85,
    "pile": 0.35,
}

FOUNDATION_LABELS = {
    "shallow_strip": "Shallow strip footing",
    "raft": "Raft",
    "pile": "Piled (below moving zone)",
}

# Burland-style damage categories 0-5.
CATEGORY_NAMES = [
    "Negligible",   # 0
    "Very slight",  # 1
    "Slight",       # 2
    "Moderate",     # 3
    "Severe",       # 4
    "Very severe",  # 5
]

# Angular-distortion boundaries between categories 0|1|2|3|4|5.
# The 1/500, 1/300, 1/150, 1/75 values are the classical screening
# thresholds; the extra 1/1000 boundary separates "negligible" from
# "very slight" as a stated convention of this tool.
BETA_BOUNDARIES = [1.0 / 1000.0, 1.0 / 500.0, 1.0 / 300.0,
                   1.0 / 150.0, 1.0 / 75.0]

# Limiting tensile strain boundaries (as a fraction, not %):
# 0.05%, 0.075%, 0.15%, 0.30% classical, plus a stated 0.025%
# negligible/very-slight convention boundary.
STRAIN_BOUNDARIES = [0.00025, 0.0005, 0.00075, 0.0015, 0.0030]

# Mitigation measures: stated reduction factors on wall deflection
# (dh), drawdown (dd) and transmitted settlement (tr), with INDICATIVE
# synthetic costs in lakh taka per neighbouring-building frontage.
# Editable placeholders for ranking practice only -- NOT estimates.
MITIGATIONS = {
    "stiffer_wall": {
        "label": "Stiffer wall system (e.g. diaphragm wall)",
        "dh_factor": 0.45, "dd_factor": 1.00, "tr_factor": 1.00,
        "cost_lakh": 85.0,
    },
    "extra_strut": {
        "label": "Additional strut level / smaller unsupported span",
        "dh_factor": 0.65, "dd_factor": 1.00, "tr_factor": 1.00,
        "cost_lakh": 35.0,
    },
    "recharge_wells": {
        "label": "Recharge wells outside the wall",
        "dh_factor": 1.00, "dd_factor": 0.35, "tr_factor": 1.00,
        "cost_lakh": 28.0,
    },
    "deeper_cutoff": {
        "label": "Deeper cut-off wall toe",
        "dh_factor": 0.80, "dd_factor": 0.55, "tr_factor": 1.00,
        "cost_lakh": 60.0,
    },
    "underpinning": {
        "label": "Underpinning / micropiles to neighbour",
        "dh_factor": 1.00, "dd_factor": 1.00, "tr_factor": 0.40,
        "cost_lakh": 95.0,
    },
    "staged_berm": {
        "label": "Staged excavation with berm",
        "dh_factor": 0.75, "dd_factor": 0.85, "tr_factor": 1.00,
        "cost_lakh": 22.0,
    },
}


def _positive(name, value):
    if value is None or not math.isfinite(value) or value <= 0:
        raise ValueError(f"{name} must be a positive finite number, "
                         f"got {value!r}")
    return float(value)


def _non_negative(name, value):
    if value is None or not math.isfinite(value) or value < 0:
        raise ValueError(f"{name} must be >= 0, got {value!r}")
    return float(value)


def wall_deflection_ratio(soil_type, support):
    """Screening delta_h_max / H for a soil + support combination."""
    if soil_type not in SOIL_K:
        raise ValueError(f"unknown soil_type {soil_type!r}; "
                         f"choose one of {sorted(SOIL_K)}")
    if support not in SUPPORT_BASE_RATIO:
        raise ValueError(f"unknown support {support!r}; "
                         f"choose one of {sorted(SUPPORT_BASE_RATIO)}")
    return SUPPORT_BASE_RATIO[support] * SOIL_RATIO_MULTIPLIER[soil_type]


def trough_shape(t):
    """
    Normalised spandrel trough shape f(t), t = x / D in [0, 1]:
        f(t) = (1 - t)^2 * (1 + t) = 1 - t - t^2 + t^3
    f(0) = 1 (maximum at the wall), f(1) = 0, monotone decreasing,
    steepest at the wall. Integral over [0, 1] is 5/12.
    """
    if t <= 0.0:
        return 1.0
    if t >= 1.0:
        return 0.0
    return (1.0 - t) ** 2 * (1.0 + t)


def trough_settlement(x, s_max, influence_distance):
    """Ground settlement (same units as s_max) at distance x behind wall."""
    x = _non_negative("distance x", x)
    d = _positive("influence distance D", influence_distance)
    return s_max * trough_shape(x / d)


def drawdown_at(x, drawdown_wall, length_scale):
    """Drawdown (m) at distance x: exponential decay from the wall."""
    x = _non_negative("distance x", x)
    dd = _non_negative("drawdown at wall", drawdown_wall)
    ls = _positive("drawdown length scale", length_scale)
    return dd * math.exp(-x / ls)


def dewatering_settlement(x, drawdown_wall, length_scale,
                          layer_thickness, mv):
    """
    Consolidation settlement (m) from dewatering at distance x.

        delta_sigma = gamma_w * drawdown(x)      [kPa = kN/m2]
        s_dw = mv * (delta_sigma / 1000) * layer_thickness
             [m2/MN * MN/m2 * m = m]

    Assumes the full drawdown acts over the whole compressible layer
    and consolidation completes -- a long-term upper-bound screening
    assumption.
    """
    thickness = _positive("compressible layer thickness", layer_thickness)
    mv = _non_negative("mv", mv)
    dd = drawdown_at(x, drawdown_wall, length_scale)
    delta_sigma_mn_m2 = GAMMA_W * dd / 1000.0
    return mv * delta_sigma_mn_m2 * thickness


def _category_from_boundaries(value, boundaries):
    cat = 0
    for b in boundaries:
        if value > b:
            cat += 1
    return cat


def category_from_beta(beta):
    """Damage category 0-5 from angular distortion beta."""
    return _category_from_boundaries(_non_negative("beta", beta),
                                     BETA_BOUNDARIES)


def category_from_strain(epsilon):
    """Damage category 0-5 from limiting tensile strain (fraction)."""
    return _category_from_boundaries(_non_negative("epsilon", epsilon),
                                     STRAIN_BOUNDARIES)


def damage_category(beta, epsilon, condition_factor=1.0):
    """
    Worse of the beta and strain categories. condition_factor > 1
    (poor existing condition / brittle finishes) scales both beta and
    epsilon before categorising; < 1 (robust, well-maintained) relaxes.
    Returns (category, category_from_beta, category_from_strain).
    """
    cf = _positive("condition factor", condition_factor)
    if not (0.5 <= cf <= 2.0):
        raise ValueError("condition factor must be between 0.5 and 2.0")
    cat_beta = category_from_beta(beta * cf)
    cat_strain = category_from_strain(epsilon * cf)
    return max(cat_beta, cat_strain), cat_beta, cat_strain


def assess(excavation_depth, distance, building_length, storeys=4,
           foundation="shallow_strip", soil_type="soft_clay",
           support="soldier_pile", drawdown_wall=2.0,
           layer_thickness=6.0, mv=0.5, condition_factor=1.0,
           settlement_factor=0.75, horizontal_factor=0.6,
           drawdown_length_factor=3.0,
           _ratio_mult=1.0, _k_mult=1.0, _mv_mult=1.0,
           _drawdown_mult=1.0, _dh_factor=1.0, _dd_factor=1.0,
           _tr_factor=1.0):
    """
    Deterministic screening assessment for one neighbouring building.

    excavation_depth H (m); distance x from wall to building near edge
    (m); building_length L perpendicular to the wall (m); drawdown_wall
    groundwater drawdown at the wall (m); layer_thickness compressible
    layer (m); mv coefficient of volume compressibility (m2/MN).
    Underscore arguments are internal multipliers used by the Monte
    Carlo and mitigation routines.
    """
    H = _positive("excavation depth H", excavation_depth)
    x = _non_negative("distance x", distance)
    L = _positive("building length L", building_length)
    storeys = _positive("storeys", storeys)
    if foundation not in FOUNDATION_TRANSMISSION:
        raise ValueError(f"unknown foundation {foundation!r}; choose "
                         f"one of {sorted(FOUNDATION_TRANSMISSION)}")
    ratio = wall_deflection_ratio(soil_type, support)  # validates soil/support
    dd_wall = _non_negative("drawdown at wall", drawdown_wall)
    thickness = _positive("compressible layer thickness", layer_thickness)
    mv = _non_negative("mv", mv)
    sf = _positive("settlement factor", settlement_factor)
    hf = _non_negative("horizontal factor", horizontal_factor)
    dlf = _positive("drawdown length factor", drawdown_length_factor)

    delta_h = ratio * _ratio_mult * _dh_factor * H          # m
    s_max = sf * delta_h                                    # m
    influence = SOIL_K[soil_type] * _k_mult * H              # D, m
    length_scale = dlf * H                                  # m
    transmission = FOUNDATION_TRANSMISSION[foundation] * _tr_factor

    def ground(xpos):
        trough = trough_settlement(xpos, s_max, influence)
        dewater = dewatering_settlement(
            xpos, dd_wall * _drawdown_mult * _dd_factor,
            length_scale, thickness, mv * _mv_mult)
        return trough, dewater

    trough_near, dew_near = ground(x)
    trough_far, dew_far = ground(x + L)
    s_near = transmission * (trough_near + dew_near)
    s_far = transmission * (trough_far + dew_far)
    differential = abs(s_near - s_far)
    beta = differential / L
    # Horizontal displacement approximated as hf * trough settlement;
    # tensile strain from its change across the building footprint.
    epsilon_h = transmission * hf * abs(trough_near - trough_far) / L
    category, cat_beta, cat_strain = damage_category(
        beta, epsilon_h, condition_factor)
    height = 3.0 * storeys  # stated storey-height assumption

    return {
        "excavation_depth_m": H,
        "distance_m": x,
        "building_length_m": L,
        "storeys": storeys,
        "building_height_m": height,
        "soil_type": soil_type,
        "support": support,
        "foundation": foundation,
        "wall_deflection_ratio": ratio,
        "delta_h_max_mm": delta_h * 1000.0,
        "s_max_mm": s_max * 1000.0,
        "influence_distance_m": influence,
        "drawdown_length_scale_m": length_scale,
        "transmission_factor": transmission,
        "trough_near_mm": trough_near * 1000.0,
        "trough_far_mm": trough_far * 1000.0,
        "dewatering_near_mm": dew_near * 1000.0,
        "dewatering_far_mm": dew_far * 1000.0,
        "s_near_mm": s_near * 1000.0,
        "s_far_mm": s_far * 1000.0,
        "differential_mm": differential * 1000.0,
        "beta": beta,
        "beta_reciprocal": (1.0 / beta) if beta > 0 else math.inf,
        "epsilon_h": epsilon_h,
        "epsilon_h_percent": epsilon_h * 100.0,
        "top_offset_mm": beta * height * 1000.0,
        "category": category,
        "category_name": CATEGORY_NAMES[category],
        "category_from_beta": cat_beta,
        "category_from_strain": cat_strain,
        "condition_factor": condition_factor,
    }


def _percentile(sorted_values, pct):
    if not sorted_values:
        raise ValueError("no values")
    if len(sorted_values) == 1:
        return sorted_values[0]
    rank = (pct / 100.0) * (len(sorted_values) - 1)
    lo = int(math.floor(rank))
    hi = min(lo + 1, len(sorted_values) - 1)
    frac = rank - lo
    return sorted_values[lo] * (1.0 - frac) + sorted_values[hi] * frac


# Lognormal sigma (ln-space) for Monte Carlo multipliers; median 1.
# Stated uncertainty assumptions, not fitted distributions.
MC_SIGMA = {"ratio": 0.45, "k": 0.25, "mv": 0.50, "drawdown": 0.35}


def monte_carlo(n=4000, seed=42, **kwargs):
    """
    Seeded Monte Carlo over lognormal multipliers (median 1) on the
    wall-deflection ratio, trough width k, mv and drawdown.
    kwargs are passed to assess(). Returns P(category >= 2) [slight or
    worse], P(category >= 3) [moderate or worse], beta percentiles and
    the category histogram.
    """
    if n < 100:
        raise ValueError("n must be at least 100")
    assess(**kwargs)  # validate base inputs once
    rng = random.Random(seed)
    betas = []
    histogram = [0] * 6
    n_ge2 = n_ge3 = 0
    for _ in range(n):
        r = assess(
            _ratio_mult=rng.lognormvariate(0.0, MC_SIGMA["ratio"]),
            _k_mult=rng.lognormvariate(0.0, MC_SIGMA["k"]),
            _mv_mult=rng.lognormvariate(0.0, MC_SIGMA["mv"]),
            _drawdown_mult=rng.lognormvariate(0.0, MC_SIGMA["drawdown"]),
            **kwargs)
        betas.append(r["beta"])
        histogram[r["category"]] += 1
        if r["category"] >= 2:
            n_ge2 += 1
        if r["category"] >= 3:
            n_ge3 += 1
    betas_sorted = sorted(betas)
    return {
        "n": n,
        "seed": seed,
        "p_category_ge2": n_ge2 / n,
        "p_category_ge3": n_ge3 / n,
        "beta_p5": _percentile(betas_sorted, 5),
        "beta_p50": _percentile(betas_sorted, 50),
        "beta_p95": _percentile(betas_sorted, 95),
        "beta_mean": statistics.fmean(betas),
        "category_histogram": histogram,
    }


def mitigations(costs=None, n_mc=2000, seed=42, **kwargs):
    """
    Rank mitigation measures by reduction in P(category >= 3)
    (moderate or worse) per lakh taka. Each measure is a stated set of
    reduction factors (see MITIGATIONS); costs are indicative/synthetic
    and editable via `costs`. The same MC seed is used throughout.
    """
    costs = dict({k: v["cost_lakh"] for k, v in MITIGATIONS.items()},
                 **(costs or {}))
    for key, value in costs.items():
        _positive(f"cost[{key}]", value)
    base = assess(**kwargs)
    base_mc = monte_carlo(n=n_mc, seed=seed, **kwargs)
    rows = []
    for key, spec in MITIGATIONS.items():
        kw = dict(kwargs, _dh_factor=spec["dh_factor"],
                  _dd_factor=spec["dd_factor"],
                  _tr_factor=spec["tr_factor"])
        r = assess(**kw)
        mc = monte_carlo(n=n_mc, seed=seed, **kw)
        p_drop = base_mc["p_category_ge3"] - mc["p_category_ge3"]
        rows.append({
            "mitigation": key,
            "label": spec["label"],
            "category": r["category"],
            "beta_reciprocal": r["beta_reciprocal"],
            "p_category_ge3": mc["p_category_ge3"],
            "p_drop": p_drop,
            "cost_lakh": costs[key],
            "p_drop_per_lakh": p_drop / costs[key],
        })
    rows.sort(key=lambda r: r["p_drop_per_lakh"], reverse=True)
    for i, row in enumerate(rows, start=1):
        row["rank"] = i
    return {
        "baseline_category": base["category"],
        "baseline_beta_reciprocal": base["beta_reciprocal"],
        "baseline_p_category_ge3": base_mc["p_category_ge3"],
        "ranked": rows,
    }


_SUPPORT_ORDER = ["sheet_pile", "soldier_pile", "diaphragm_wall", "top_down"]


def sensitivity(**kwargs):
    """
    One-at-a-time sensitivity of beta / category: excavation depth,
    distance, support stiffness (one step each way), drawdown and mv.
    Returns a list of {parameter, low_label, low_beta, low_category,
    high_label, high_beta, high_category}.
    """
    base = assess(**kwargs)
    out = []

    def add(parameter, low_label, low_kw, high_label, high_kw):
        lo = assess(**dict(kwargs, **low_kw))
        hi = assess(**dict(kwargs, **high_kw))
        out.append({
            "parameter": parameter,
            "low_label": low_label, "low_beta": lo["beta"],
            "low_category": lo["category"], "low_s_near_mm": lo["s_near_mm"],
            "high_label": high_label, "high_beta": hi["beta"],
            "high_category": hi["category"], "high_s_near_mm": hi["s_near_mm"],
            "base_beta": base["beta"],
        })

    H = kwargs["excavation_depth"]
    x = kwargs["distance"]
    add("Excavation depth H", f"H x 0.75 ({0.75*H:.1f} m)",
        {"excavation_depth": 0.75 * H},
        f"H x 1.25 ({1.25*H:.1f} m)", {"excavation_depth": 1.25 * H})
    add("Distance x", f"x = {max(0.0, x-3.0):.1f} m",
        {"distance": max(0.0, x - 3.0)},
        f"x = {x+5.0:.1f} m", {"distance": x + 5.0})
    idx = _SUPPORT_ORDER.index(kwargs.get("support", "soldier_pile"))
    flex = _SUPPORT_ORDER[max(0, idx - 1)]
    stiff = _SUPPORT_ORDER[min(len(_SUPPORT_ORDER) - 1, idx + 1)]
    add("Support stiffness", SUPPORT_LABELS[flex], {"support": flex},
        SUPPORT_LABELS[stiff], {"support": stiff})
    dd = kwargs.get("drawdown_wall", 2.0)
    add("Drawdown at wall", f"{0.5*dd:.1f} m", {"drawdown_wall": 0.5 * dd},
        f"{1.5*dd:.1f} m", {"drawdown_wall": 1.5 * dd})
    mv = kwargs.get("mv", 0.5)
    add("mv (compressibility)", f"{0.5*mv:.2f} m2/MN", {"mv": 0.5 * mv},
        f"{1.5*mv:.2f} m2/MN", {"mv": 1.5 * mv})
    return out


def portfolio_ranking(buildings, n_mc=2000, seed=7):
    """
    Rank neighbouring buildings by priority score =
    P(category >= 3) x occupants x vulnerability factor.
    Each building is a dict of assess() kwargs plus building_id,
    occupants and vulnerability. A precomputed p_moderate may be
    supplied instead of running Monte Carlo.
    """
    rows = []
    for i, b in enumerate(buildings):
        occupants = _positive("occupants", b["occupants"])
        vulnerability = _positive("vulnerability", b.get("vulnerability", 1.0))
        kwargs = {k: v for k, v in b.items()
                  if k not in ("building_id", "name", "occupants",
                               "vulnerability", "p_moderate")}
        if b.get("p_moderate") is not None:
            p_mod = float(b["p_moderate"])
            if not (0.0 <= p_mod <= 1.0):
                raise ValueError("p_moderate must be between 0 and 1")
        else:
            p_mod = monte_carlo(n=n_mc, seed=seed + i,
                                **kwargs)["p_category_ge3"]
        a = assess(**kwargs)
        rows.append({
            "building_id": b["building_id"],
            "occupants": occupants,
            "vulnerability": vulnerability,
            "p_moderate": p_mod,
            "priority_score": p_mod * occupants * vulnerability,
            "category": a["category"],
            "category_name": a["category_name"],
            "beta_reciprocal": a["beta_reciprocal"],
            "s_near_mm": a["s_near_mm"],
        })
    rows.sort(key=lambda r: r["priority_score"], reverse=True)
    for i, row in enumerate(rows, start=1):
        row["rank"] = i
    return rows


def load_sample_buildings(path=None):
    """Load the bundled SYNTHETIC neighbouring-buildings CSV."""
    if path is None:
        path = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                            "sample_buildings_synthetic.csv")
    buildings = []
    with open(path, newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            buildings.append({
                "building_id": row["building_id"],
                "name": row["name_synthetic"],
                "excavation_depth": float(row["excavation_depth_H_m"]),
                "distance": float(row["distance_x_m"]),
                "building_length": float(row["building_length_L_m"]),
                "storeys": float(row["storeys"]),
                "foundation": row["foundation"],
                "soil_type": row["soil_type"],
                "support": row["support"],
                "drawdown_wall": float(row["drawdown_wall_m"]),
                "layer_thickness": float(row["layer_thickness_m"]),
                "mv": float(row["mv_m2_per_MN"]),
                "condition_factor": float(row["condition_factor"]),
                "occupants": float(row["occupants"]),
                "vulnerability": float(row["vulnerability"]),
            })
    return buildings


# Worked example (synthetic): a 9 m deep basement excavation in Dhaka
# soft clay, soldier-pile wall, 3 m from an older 4-storey masonry
# building on strip footings, with 2 m drawdown at the wall.
EXAMPLE = dict(excavation_depth=9.0, distance=3.0, building_length=12.0,
               storeys=4, foundation="shallow_strip",
               soil_type="soft_clay", support="soldier_pile",
               drawdown_wall=2.0, layer_thickness=6.0, mv=0.5,
               condition_factor=1.15)


def _fmt_beta(beta):
    return f"1/{1.0/beta:.0f}" if beta > 0 else "0"


def main():
    ex = EXAMPLE
    a = assess(**ex)
    print("Bangladesh deep-excavation damage screening "
          "(neighbouring buildings)")
    print("=" * 66)
    print("Worked example (SYNTHETIC): 9 m basement excavation in soft")
    print("clay, soldier-pile wall, older 4-storey building on strip")
    print("footings 3 m from the wall, 2 m drawdown at the wall.")
    print()
    print(f"Wall deflection ratio delta_h/H = "
          f"{a['wall_deflection_ratio']:.4f}  ->  delta_h_max = "
          f"{a['delta_h_max_mm']:.0f} mm")
    print(f"Max ground settlement s_max     = {a['s_max_mm']:.0f} mm "
          f"(0.75 x delta_h_max, assumed)")
    print(f"Influence distance D = 3H       = "
          f"{a['influence_distance_m']:.0f} m")
    print(f"Settlement near / far edge      = {a['s_near_mm']:.0f} / "
          f"{a['s_far_mm']:.0f} mm "
          f"(trough {a['trough_near_mm']:.0f}/{a['trough_far_mm']:.0f} + "
          f"dewatering {a['dewatering_near_mm']:.0f}/"
          f"{a['dewatering_far_mm']:.0f} mm)")
    print(f"Differential settlement         = {a['differential_mm']:.0f} mm "
          f"over L = {a['building_length_m']:.0f} m")
    print(f"Angular distortion beta         = {_fmt_beta(a['beta'])}")
    print(f"Horizontal tensile strain       = "
          f"{a['epsilon_h_percent']:.3f} %")
    print(f"Damage category                 = {a['category']} "
          f"({a['category_name']})  [beta: {a['category_from_beta']}, "
          f"strain: {a['category_from_strain']}, condition factor "
          f"{a['condition_factor']}]")

    mc = monte_carlo(n=4000, seed=42, **ex)
    print()
    print(f"Monte Carlo (n={mc['n']}, seed={mc['seed']}, lognormal "
          f"multipliers):")
    print(f"  P(category >= 2, slight+)   = {mc['p_category_ge2']:.1%}")
    print(f"  P(category >= 3, moderate+) = {mc['p_category_ge3']:.1%}")
    print(f"  beta percentiles 5/50/95    = {_fmt_beta(mc['beta_p5'])} / "
          f"{_fmt_beta(mc['beta_p50'])} / {_fmt_beta(mc['beta_p95'])}")
    print(f"  category histogram 0-5      = {mc['category_histogram']}")

    mit = mitigations(n_mc=2000, seed=42, **ex)
    print()
    print(f"Mitigations ranked by drop in P(moderate+) per lakh taka "
          f"(baseline P = {mit['baseline_p_category_ge3']:.1%}; costs "
          f"INDICATIVE/synthetic):")
    for row in mit["ranked"]:
        print(f"  {row['rank']}. {row['label']:<48s} "
              f"P {row['p_category_ge3']:.1%}  drop {row['p_drop']:.1%}  "
              f"cost {row['cost_lakh']:.0f} lakh  "
              f"drop/lakh {row['p_drop_per_lakh']:.4f}")

    print()
    print("One-at-a-time sensitivity (beta, category):")
    for s in sensitivity(**ex):
        print(f"  {s['parameter']:<24s} {s['low_label']:<34s} "
              f"{_fmt_beta(s['low_beta'])} (cat {s['low_category']})   |   "
              f"{s['high_label']:<34s} {_fmt_beta(s['high_beta'])} "
              f"(cat {s['high_category']})")

    print("  Note: a deeper excavation also widens the trough (D = kH) and")
    print("  the drawdown zone, so absolute settlement rises with H while")
    print("  the differential across a fixed building need not.")
    print()
    print("Portfolio ranking of SYNTHETIC neighbouring buildings "
          "(score = P(moderate+) x occupants x vulnerability):")
    for row in portfolio_ranking(load_sample_buildings()):
        print(f"  {row['rank']:2d}. {row['building_id']:<9s} "
              f"P(moderate+) = {row['p_moderate']:.1%}  "
              f"occupants = {row['occupants']:.0f}  "
              f"score = {row['priority_score']:.1f}  "
              f"category {row['category']} ({row['category_name']}), "
              f"beta {_fmt_beta(1.0/row['beta_reciprocal'])}, "
              f"s_near = {row['s_near_mm']:.0f} mm")
    print()
    print("Screening only: synthetic data, stated assumptions, indicative")
    print("costs. Not a substitute for site investigation, numerical")
    print("modelling, monitoring, or professional design review.")


if __name__ == "__main__":
    main()
