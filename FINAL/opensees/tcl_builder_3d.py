# -*- coding: utf-8 -*-
"""
OpenSees Tcl builder for 3D two-span continuous beam with U-plate connection.

Axes: X=length, Y=vertical, Z=width

"""
from __future__ import annotations

from pathlib import Path
from typing import Dict, List, Tuple
import math


def _safe_float(x, default=0.0):
    try:
        return float(x)
    except Exception:
        return float(default)


def _parse_pattern_list(v) -> List[int]:
    
    if v is None:
        return []
    if isinstance(v, (list, tuple)):
        out = []
        for a in v:
            try:
                out.append(int(a))
            except Exception:
                pass
        return out
    if isinstance(v, str):
        parts = [p.strip() for p in v.replace(";", ",").split(",")]
        out = []
        for p in parts:
            if p == "":
                continue
            try:
                out.append(int(float(p)))
            except Exception:
                continue
        return out
    return []


def symmetric_offsets(n: int, pitch: float) -> List[float]:
    """n points symmetric about 0. For even n, no point exactly at 0."""
    n = int(n)
    if n <= 0 or pitch <= 0:
        return []
    offs: List[float] = []
    if n % 2 == 1:
        offs.append(0.0)
        kmax = (n - 1) // 2
        for k in range(1, kmax + 1):
            offs += [k * pitch, -k * pitch]
    else:
        kmax = n // 2
        for k in range(1, kmax + 1):
            v = (k - 0.5) * pitch
            offs += [v, -v]
    return sorted(offs)


def trim_symmetric_about_center(vals: List[float], center: float, vmin: float, vmax: float, tol: float = 1e-6) -> List[float]:
    """
    Enforce symmetric pairs about 'center' after trimming to [vmin, vmax].
    Keeps center if present and within range.
    """
    raw = [v for v in vals if (vmin - tol) <= v <= (vmax + tol)]
    if not raw:
        return []
    s = set([round(v, 6) for v in raw])
    keep: List[float] = []
    for v in raw:
        if abs(v - center) <= tol:
            if vmin <= v <= vmax:
                keep.append(center)
            continue
        partner = 2.0 * center - v
        if round(partner, 6) in s:
            if vmin <= v <= vmax and vmin <= partner <= vmax:
                keep.append(v)
    keep = sorted(set([round(v, 6) for v in keep]))
    return keep


def build_two_span_pointload_tcl_3d(params: dict, tcl_path: str | Path) -> dict:
    """Write a 3D Tcl model. Returns build info for post-processing."""
    tcl_path = Path(tcl_path)
    tcl_path.parent.mkdir(parents=True, exist_ok=True)

    # ============================================================
    # PARAMETER NAME MAPPING (GUI → tcl_builder)
    # GUI uses different names than this builder expects
    # ============================================================
    beam = params.get("beam") 
    plate = params.get("plate")
    mats = params.get("materials")
    reb = params.get("rebar")
    conn = params.get("connection")
    ana = params.get("analysis")
    
    # Map beam parameters
    if "span" in beam and "span_L" not in beam:
        beam["span_L"] = beam["span"]
    if "end_offset_mm" in beam and "end_offset" not in beam:
        beam["end_offset"] = beam["end_offset_mm"]
    
    # Map plate parameters
    if "plate_eps_u" in mats and "eps_u_plate" not in plate:
        plate["eps_u_plate"] = mats["plate_eps_u"]
    # eps_u_plate is REQUIRED in plate section
    if "length" in plate and "plate_length" not in plate:
        plate["plate_length"] = plate["length"]
    
    # Map material parameter names
    if "fy_rebar" in mats and "fy" not in mats:
        mats["fy"] = mats["fy_rebar"]
    if "rebar_E" in mats and "Es" not in mats:
        mats["Es"] = mats["rebar_E"] if mats["rebar_E"] > 0 else 200000.0
    if "rebar_b" in mats and "b_steel" not in mats:
        mats["b_steel"] = mats["rebar_b"] if mats["rebar_b"] > 0 else 0.01
    if "plate_E" in mats and "Es_plate" not in mats:
        mats["Es_plate"] = mats["plate_E"] if mats["plate_E"] > 0 else 200000.0
    if "plate_b" in mats and "b_plate" not in mats:
        mats["b_plate"] = mats["plate_b"] if mats["plate_b"] > 0 else 0.01
    if "bolt_E" in mats and "Es_bolt" not in mats:
        mats["Es_bolt"] = mats["bolt_E"] if mats["bolt_E"] > 0 else 210000.0
    if "bolt_b" in mats and "b_bolt" not in mats:
        mats["b_bolt"] = mats["bolt_b"] if mats["bolt_b"] > 0 else 0.005
    if "rebar_R0" in mats and "R0" not in mats:
        mats["R0"] = mats["rebar_R0"]
    if "rebar_cR1" in mats and "cR1" not in mats:
        mats["cR1"] = mats["rebar_cR1"]
    if "rebar_cR2" in mats and "cR2" not in mats:
        mats["cR2"] = mats["rebar_cR2"]
    if "nu_c" not in mats:
        mats["nu_c"] = 0.20  # Default Poisson's ratio
    
    # Map analysis parameters
    if "geom_transf" not in ana:
        ana["geom_transf"] = "PDelta"
    if "include_shear_deformation" not in ana:
        ana["include_shear_deformation"] = True
    if "validation_mode" not in ana:
        ana["validation_mode"] = False
    if "hog_zone_ratio" not in ana:
        ana["hog_zone_ratio"] = 0.15
    
    # Map connection parameters (add missing defaults)
    if "web_bolts" in conn:
        web = conn["web_bolts"]
        if "slip_reduction_factor" not in web:
            web["slip_reduction_factor"] = 20.0
        if "stiffness_factor" not in web:
            web["stiffness_factor"] = 1.0
        if "strength_factor" not in web:
            web["strength_factor"] = 1.0
    
    if "top_anchors" in conn:
        top = conn["top_anchors"]
        if "slip_reduction_factor" not in top:
            top["slip_reduction_factor"] = 10.0
        if "stiffness_factor" not in top:
            top["stiffness_factor"] = 1.0
        if "strength_factor" not in top:
            top["strength_factor"] = 1.0
        if "shear_k0" not in top:
            top["shear_k0"] = 15000.0
        if "shear_vy0" not in top:
            top["shear_vy0"] = 50000.0
        if "shear_factor" not in top:
            top["shear_factor"] = 1.0

    reb_disc = reb.get("discontinuity", {}) or {}
    bottom_rebar_gap = float(reb_disc.get("bottom_rebar_gap_mm", 0.0))  # Optional: default 0
    top_rebar_gap = float(reb_disc.get("top_rebar_gap_mm", 0.0))  # Optional: default 0

 
    b = float(beam["b"])  # REQUIRED: width (Z) mm
    t_side = float(plate["t_side"])  # REQUIRED: side plate thickness mm
    span_L_val = float(beam["span_L"])  # REQUIRED
    end_off_val = float(beam["end_offset"])  # REQUIRED
    plate_length_val = float(plate["plate_length"])  # REQUIRED

    # ============================================================
    # INPUT VALIDATION (CRITICAL!)
    # ============================================================
    validation_errors = []
    validation_warnings = []
    
    # Check 1: Span geometry
    if span_L_val <= end_off_val:
        validation_errors.append("❌ CRITICAL: span_L must be > end_offset")
    
    # Check 2: Web bolt configuration (auto-calculated length)
    web_check = conn.get("web_bolts", {})
    web_length_calc = b + 2.0 * t_side  # Auto-calculated
    
    if "embed" in web_check:
        web_embed_input = float(web_check.get("embed", 0))
        if abs(web_embed_input - web_length_calc) > 5.0:
            validation_warnings.append(
                f"⚠️ WARNING: web_bolts.embed ({web_embed_input:.1f}mm) differs from "
                f"auto-calculated value ({web_length_calc:.1f}mm = b + 2*t_side). "
                f"Using input value, but check if correct!"
            )
    
    # Check friction parameters if enabled
    if "friction_coef" in web_check:
        web_friction = float(web_check["friction_coef"])
        if web_friction > 0.6:
            validation_warnings.append(
                f"⚠️ WARNING: friction_coef = {web_friction:.2f} is unusually high! "
                f"Typical range: 0.3-0.5 for steel-concrete."
            )
    
    # Check 3: Plate coverage for rebar discontinuity
    if bottom_rebar_gap > 0:
        rebar_cutoff = 40.0
        min_plate_length = 2 * rebar_cutoff + bottom_rebar_gap
        
        if plate_length_val < min_plate_length:
            validation_warnings.append(
                f"⚠️ WARNING: Plate length ({plate_length_val}mm) may be too short! "
                f"Recommended minimum: {min_plate_length}mm to cover rebar discontinuity."
            )
    
    # Print validation results
    if validation_errors:
        print("\n" + "="*70)
        print("❌ CRITICAL VALIDATION ERRORS:")
        print("="*70)
        for err in validation_errors:
            print(f"  {err}")
        print("="*70)
        print("CANNOT PROCEED - Fix config.json first!")
        print("="*70 + "\n")
        raise ValueError("Critical validation errors detected. See messages above.")
    
    if validation_warnings:
        print("\n" + "="*70)
        print("⚠️ VALIDATION WARNINGS:")
        print("="*70)
        for warn in validation_warnings:
            print(f"  {warn}")
        print("="*70)
        print("Continuing anyway... but check if settings are correct.")
        print("="*70 + "\n")

    # ============================================================
    # GEOMETRY - Read remaining parameters (critical ones already extracted above)
    # ============================================================
    # Beam geometry (b, span_L, end_off already extracted for validation)
    h = float(beam["h"])                    # depth (Y) mm - REQUIRED
    cover = float(beam["cover"])            # concrete cover mm - REQUIRED
    
    # Fiber divisions - these are analysis parameters (not design parameters)
    # If not provided, calculate automatically based on dimensions
    if "nfY" in beam and "nfZ" in beam:
        nfY = int(beam["nfY"])              # fiber divisions in Y - from config
        nfZ = int(beam["nfZ"])              # fiber divisions in Z - from config
    else:
        # Auto-calculate: ~1 fiber per 15-25mm gives good accuracy
        nfY = max(16, min(48, int(round(h / 15.0))))   # Y direction (height)
        nfZ = max(12, min(40, int(round(b / 15.0))))   # Z direction (width)
        print(f"[INFO] Auto-calculated fiber divisions: nfY={nfY} (h={h:.0f}mm), nfZ={nfZ} (b={b:.0f}mm)")
    
    span_L = span_L_val  # Use validated value
    end_off = end_off_val  # Use validated value
    
    # Plate geometry (t_side, plate_length already extracted for validation)
    t_top = float(plate["t_top"])                 # top plate thickness mm - REQUIRED
    plate_length = plate_length_val  # Use validated value
    bp = b + 2 * t_side                           # top plate width = beam width + 2×side thickness
    eps_u_plate = float(plate["eps_u_plate"])     # ultimate strain - REQUIRED
    
    # ============================================================
    # ANALYSIS SETTINGS - Read from inputs (NO defaults for required params!)
    # ============================================================
    n_elem = int(ana["n_elem_per_span"])            # REQUIRED
    max_steps = int(ana["max_steps"])               # REQUIRED
    dU = float(ana["dU_mm"])                        # REQUIRED
    target_disp = float(ana["target_disp_mm"])      # REQUIRED
    load_span = str(ana["load_span"])               # REQUIRED
    control_node_pref = str(ana["control_node"])    # REQUIRED
    tol = float(ana["tolerance"])                   # REQUIRED
    max_iter = int(ana["max_iter"])                 # REQUIRED
    geom_transf_type = str(ana["geom_transf"]).strip()  # REQUIRED
    include_shear = bool(ana["include_shear_deformation"])  # REQUIRED
    validation_mode = bool(ana["validation_mode"])  # REQUIRED
    hog_zone_ratio = float(ana["hog_zone_ratio"])   # REQUIRED
    
    # OPTIONAL solver settings (these genuinely have sensible defaults)
    guided_loading = ana.get("guided_loading", True)  # OPTIONAL: default True
    if isinstance(guided_loading, str):
        guided_loading = guided_loading.strip().lower() in ("1", "true", "yes", "y", "on")
    else:
        guided_loading = bool(guided_loading)
    
    test_type = ana.get("test_type", "Auto")  # OPTIONAL: convergence test
    algorithm = ana.get("algorithm", "Auto")  # OPTIONAL: solution algorithm
    line_search_eta = float(ana.get("line_search_eta", 0.8))  # OPTIONAL: line search param

    
    values_type = str(mats.get("values_type", "nominal")).strip().lower()  # OPTIONAL
    use_expected = validation_mode or (values_type == "expected")
    
    # Conversion factors for expected values
    fc_multiplier = 1.30 if use_expected else 1.0
    fy_rebar_multiplier = 1.15 if use_expected else 1.0
    fy_plate_multiplier = 1.10 if use_expected else 1.0
    fy_bolt_multiplier = 1.10 if use_expected else 1.0
    
    # Concrete strength (MPa) - negative for compression in OpenSees
    fc_input = float(mats["fc"])                    # REQUIRED
    fc = -abs(fc_input * fc_multiplier)
    
    # Concrete derived properties (ACI)
    Ec = 4700.0 * (abs(fc) ** 0.5)
    epsc0 = -(2.0 * abs(fc) / Ec)
    ft = 0.33 * (abs(fc) ** 0.5)
    Ets = 0.10 * Ec
    fcu = 0.10 * fc
    epscu = 20.0 * epsc0
    
    # Steel yield strengths (MPa)
    fy_rebar_input = float(mats["fy"])              # REQUIRED
    fy_plate_input = float(mats["fy_plate"])        # REQUIRED
    fy_bolt_input = float(mats["fy_bolt"])          # REQUIRED
    fy_rebar = fy_rebar_input * fy_rebar_multiplier
    fy_plate = fy_plate_input * fy_plate_multiplier
    fy_bolt = fy_bolt_input * fy_bolt_multiplier
    
    # Steel elastic modulus and hardening
    Es_rebar = float(mats["Es"])                    # REQUIRED
    Es_plate = float(mats["Es_plate"])              # REQUIRED
    Es_bolt = float(mats["Es_bolt"])                # REQUIRED
    b_steel = float(mats["b_steel"])                # REQUIRED
    b_rebar = b_steel
    b_plate = float(mats["b_plate"])                # REQUIRED
    b_bolt = float(mats["b_bolt"])                  # REQUIRED
    
    # Steel02 curvature parameters (Menegotto-Pinto)
    R0 = float(mats["R0"])                          # REQUIRED
    cR1 = float(mats["cR1"])                        # REQUIRED
    cR2 = float(mats["cR2"])                        # REQUIRED
    
    # Concrete Poisson ratio
    nu_c = 0.2                      

    # ============================================================
    # CONNECTION - Read from inputs (NO defaults!)
    # ============================================================
    web = conn["web_bolts"]                         # REQUIRED section
    top = conn["top_anchors"]                       # REQUIRED section
    
    # Contact parameters (extract early as needed for element creation)
    contact_params = conn.get("contact", {}) or {}  # OPTIONAL section
    contact_enabled = bool(contact_params.get("enabled", True))  # Default: True
    
    # Web bolts - FULLY CORRECTED
    web_edge = float(web["edge_x"])                 # REQUIRED
    web_pitch = float(web["pitch_x"])               # REQUIRED
    gage_y = float(web["gage_y"])                   # REQUIRED
    d_web = float(web["bolt_d"])                    # REQUIRED
    
    # ✅ SIMPLIFIED: Web bolt parameters (only geometry needed)
    web_pat = _parse_pattern_list(web["pattern"])          # REQUIRED
    
    # Top anchors (only geometry needed)
    top_edge = float(top["edge_x"])                         # REQUIRED
    top_pitch = float(top["pitch_x"])                       # REQUIRED
    gage_z = float(top["gage_z"])                           # REQUIRED
    d_anchor = float(top["anchor_d"])                       # REQUIRED
    embed = float(top["embed"])                             # REQUIRED
    top_pat = _parse_pattern_list(top["pattern"])           # REQUIRED

    # Derived clearances (calculated from inputs)
    edge_clear_y = cover + d_web / 2.0
    edge_clear_z = cover + d_anchor / 2.0

    y_min_bolt = -h / 2.0 + edge_clear_y
    y_max_bolt = +h / 2.0 - edge_clear_y

    z_min_anchor = -bp / 2.0 + edge_clear_z
    z_max_anchor = +bp / 2.0 - edge_clear_z

  
    L_clear = span_L - end_off
    if L_clear <= 0:
        raise ValueError("Invalid geometry: span_L must be greater than end_off.")

    x0 = 0.0
    xL_end = end_off
    xM = span_L
    xR_end = 2.0 * span_L - end_off
    xEnd = 2.0 * span_L

    xJL = xM
    xJR = xM

    # Plate extent
    xP0 = xM - plate_length / 2.0
    xP1 = xM + plate_length / 2.0

    # Load points
    xLoadL = xL_end + 0.5 * L_clear
    xLoadR = xM + 0.5 * L_clear

 
    from itertools import cycle

    def _generate_row_positions(x_face: float, x_plate_end: float, edge: float, pitch: float) -> List[float]:
    
        xs_loc: List[float] = []
        edge = float(edge)
        pitch = float(pitch)
        if pitch <= 0.0:
            return xs_loc
        x = float(x_face) + edge
        x_max = float(x_plate_end) - edge
        # Guard against nonsense geometry (edge exceeding available length)
        if x > x_max + 1e-12:
            return xs_loc
        while x <= x_max + 1e-9:
            xs_loc.append(float(x))
            x += pitch
        return xs_loc

    # --- A) Web bolts (shear) ---
    web_rows: List[Tuple[float, int]] = []

    design_audit = {"applied": False, "web_bolts": None, "top_anchors": None}

    web_right = _generate_row_positions(xJR, xP1, web_edge, web_pitch)
    
    web_pat_cycle = cycle(web_pat if web_pat else [2])
    for xR in web_right:
        nmult = int(next(web_pat_cycle))
        if nmult <= 0:
            continue
        xL = 2.0 * xM - xR  # mirror about joint center
        for x in (xL, xR):
            if xP0 - 1e-6 <= x <= xP1 + 1e-6:
                web_rows.append((float(x), nmult))

    # --- B) Top anchors (tension) ---
    top_rows: List[Tuple[float, int]] = []
    top_right = _generate_row_positions(xJR, xP1, top_edge, top_pitch)
    top_pat_cycle = cycle(top_pat if top_pat else [2])
    for xR in top_right:
        nmult = int(next(top_pat_cycle))
        if nmult <= 0:
            continue
        xL = 2.0 * xM - xR
        for x in (xL, xR):
            if xP0 - 1e-6 <= x <= xP1 + 1e-6:
                top_rows.append((float(x), nmult))

    def _lin(a, b, n):
        if n <= 1:
            return [a, b]
        return [a + (b - a) * i / (n - 1) for i in range(n)]

    xs: List[float] = []
    xs += _lin(x0, xLoadL, max(3, n_elem // 2))[:-1]
    xs += _lin(xLoadL, xJL, max(3, n_elem // 2))[:-1]
    xs += [xJL, xJR]
    xs += _lin(xJR, xLoadR, max(3, n_elem // 2))[:-1]
    xs += _lin(xLoadR, xEnd, max(3, n_elem // 2))
    xs += [xL_end, xM, xR_end, xP0, xP1, xLoadL, xLoadR, x0, xEnd]
    xs += [x for x,_ in web_rows] + [x for x,_ in top_rows]
    xs = sorted(set([round(x, 6) for x in xs]))
    xs_rc = [x for x in xs if (x <= xJL + 1e-9) or (x >= xJR - 1e-9)]

    xp = sorted(set([round(x, 6) for x in ([xP0, xP1, xM] + [x for x,_ in web_rows] + [x for x,_ in top_rows])]))

    # ---- Node tags ----
    tag = 1
    def new_tag():
        nonlocal tag
        t = tag
        tag += 1
        return t

    node_ids: Dict[str, int] = {}

    # ---- Tcl writing ----
    out_lines: List[str] = []
    def w(line=""):
        out_lines.append(line)

    # Track all created node tags (for FeView-friendly recorders)
    node_tags: List[int] = []
    def wn(n: int, x: float, y: float, z: float):
        """Write a 3D node and track its tag for recorders."""
        node_tags.append(n)
        w(f"node {n} {x:.6g} {y:.6g} {z:.6g}")


    w("model BasicBuilder -ndm 3 -ndf 6")
    w("")
    w("# ============================================================")
    w("# UNITS: mm - N - MPa (CONSISTENT)")
    w("# ============================================================")
    w("# Length:  mm (millimeters)")
    w("# Force:   N (Newtons)")
    w("# Stress:  MPa = N/mm²")
    w("# Moment:  N·mm")
    w("# ALL inputs and outputs use these units")
    w("# ============================================================")
    w("")
    w("# ---- Folders ----")
    w("if {[info exists ::env(RESULTS_DIR)]} {")
    w("    set resultsDir $::env(RESULTS_DIR)")
    w("} else {")
    w("    set resultsDir \"results\"")
    w("}")
    w("file mkdir $resultsDir")
    w("")

    # ---- Nodes: RC centerline ----
    rc_nodes: Dict[float, int] = {}
    for x in xs_rc:
        n = new_tag()
        rc_nodes[round(x, 6)] = n
        # Place nodes at their actual x positions
        wn(n, x, 0.0, 0.0)

    # ---- Ensure support nodes exist ----
    # Left support node
    nLS = rc_nodes.get(round(xL_end, 6))
    if nLS is None:
        nLS = new_tag()
        rc_nodes[round(xL_end, 6)] = nLS
        wn(nLS, xL_end, 0.0, 0.0)
        w(f"# NOTE: Created left support node {nLS} at x={xL_end:.6g}")
    
    # Right support node
    nRS = rc_nodes.get(round(xR_end, 6))
    if nRS is None:
        nRS = new_tag()
        rc_nodes[round(xR_end, 6)] = nRS
        wn(nRS, xR_end, 0.0, 0.0)
        w(f"# NOTE: Created right support node {nRS} at x={xR_end:.6g}")
    
    # ---- Middle support node ----
    nMS = rc_nodes.get(round(xM, 6))
    if nMS is None:
        nMS = new_tag()
        rc_nodes[round(xM, 6)] = nMS
        wn(nMS, xM, 0.0, 0.0)
    
    nJL = nMS
    nJR = nMS
    

 
    # readings become meaningless.
    def _nearest_rc_node(target_x: float, tol_mm: float = 1.0):
        if not rc_nodes:
            return None
        key = round(float(target_x), 6)
        if key in rc_nodes:
            return rc_nodes[key]
        # Nearest existing node (guard against float rounding mismatch)
        best_key = min(rc_nodes.keys(), key=lambda k: abs(k - float(target_x)))
        if abs(best_key - float(target_x)) <= tol_mm:
            return rc_nodes[best_key]
        return None

    # Load nodes (midspan of each span)
    nLoadL = _nearest_rc_node(xLoadL)
    if nLoadL is None:
        nLoadL = new_tag()
        rc_nodes[round(xLoadL, 6)] = nLoadL
        wn(nLoadL, xLoadL, 0.0, 0.0)
        w(f"# NOTE: Forced creation of left load node {nLoadL} at x={xLoadL:.6g} (added to mesh)")

    nLoadR = _nearest_rc_node(xLoadR)
    if nLoadR is None:
        nLoadR = new_tag()
        rc_nodes[round(xLoadR, 6)] = nLoadR
        wn(nLoadR, xLoadR, 0.0, 0.0)
        w(f"# NOTE: Forced creation of right load node {nLoadR} at x={xLoadR:.6g} (added to mesh)")

    # Control node selection (must be an EXISTING beam node)
    _ls = str(load_span).strip().lower()
    _pref = str(control_node_pref).strip().lower()
    if _ls.startswith('r'):
        ctl_x = xLoadR
    elif _ls.startswith('l'):
        ctl_x = xLoadL
    else:
        ctl_x = xLoadL  # default for Both/Auto

    if _pref.startswith('r'):
        ctl_x = xLoadR
    elif _pref.startswith('l'):
        ctl_x = xLoadL

    ctl_node = _nearest_rc_node(ctl_x)
    if ctl_node is None:
        # Fallback: use the active load node (always connected)
        ctl_node = nLoadL if abs(ctl_x - xLoadL) <= abs(ctl_x - xLoadR) else nLoadR
        ctl_x = xLoadL if ctl_node == nLoadL else xLoadR
        w(f"# WARNING: control x not found on mesh; using load node {ctl_node} at x={ctl_x:.6g}")


    node_ids.update({
        "nLS": nLS, 
        "nMS": nMS, 
        "nRS": nRS, 
        "nJL": nJL, 
        "nJR": nJR,
        "xL_end": xL_end,
        "xM": xM,
        "xR_end": xR_end,
    })
    w("")
    w(f"# Support nodes: nLS={nLS} at x={xL_end:.6g}, nMS={nMS} at x={xM:.6g}, nRS={nRS} at x={xR_end:.6g}")
    w("")


    # ============================================================
    w("# ============================================================")
    w("# BOUNDARY CONDITIONS")
    w("# ============================================================")
    
    w("# Left support: Roller (Ux free, Rz free for in-plane bending)")
    w(f"fix {nLS} 0 1 1 1 1 0")

    # Middle support - Pin (Ux fixed)
    mid_reac_node = nMS
    w("# Middle support: Pin (Ux fixed, Rz free for in-plane bending)")
    w(f"fix {nMS} 1 1 1 1 1 0")
    
    w("# Right support: Roller (Ux free, Rz free for in-plane bending)")
    w(f"fix {nRS} 0 1 1 1 1 0")
    w("")
    
  
    # ============================================================
    guided_loading_active = guided_loading  # Use value from top of function
    if guided_loading_active:
        w("# GUIDED LOADING: Actuator constraints at load points")
        w("# Ux, Uz fixed (actuator moves vertically only); Uy free; rotations free")
        if load_span in ("Left", "Both"):
            _nLL = rc_nodes.get(round(xLoadL, 6))
            if _nLL is not None:
                w(f"fix {_nLL} 1 0 1 0 0 0  ;# nLoadL: Ux, Uz fixed (guided actuator)")
        if load_span in ("Right", "Both"):
            _nLR = rc_nodes.get(round(xLoadR, 6))
            if _nLR is not None:
                w(f"fix {_nLR} 1 0 1 0 0 0  ;# nLoadR: Ux, Uz fixed (guided actuator)")
        w("")
    
    node_ids.update({"nMS_reac": mid_reac_node})
  
  
    
    if geom_transf_type.lower() == "corotational":
        w("# Geometric Transformation: Corotational (full geometric nonlinearity)")
        w("geomTransf Corotational 1 0 0 1")
    elif geom_transf_type.lower() == "linear":
        w("# Geometric Transformation: Linear (WARNING: ignores P-Delta effects!)")
        w("geomTransf Linear 1 0 0 1")
    else:
        # Default: PDelta (recommended)
        w("# Geometric Transformation: PDelta (includes second-order effects)")
        w("geomTransf PDelta 1 0 0 1")
    w("")


    w("# Materials")
    
    # Log expected value adjustments
    if use_expected:
        w("# ============================================================")
        w("# MATERIAL VALUES: EXPECTED (for validation against experiments)")
        w("# ============================================================")
        w(f"# Concrete: f'c = {fc_input:.1f} MPa (nominal) × {fc_multiplier:.2f} = {abs(fc):.1f} MPa (expected)")
        w(f"# Rebar:    fy  = {fy_rebar_input:.1f} MPa (nominal) × {fy_rebar_multiplier:.2f} = {fy_rebar:.1f} MPa (expected)")
        w(f"# Plate:    fy  = {fy_plate_input:.1f} MPa (nominal) × {fy_plate_multiplier:.2f} = {fy_plate:.1f} MPa (expected)")
        w(f"# Bolt:     fy  = {fy_bolt_input:.1f} MPa (nominal) × {fy_bolt_multiplier:.2f} = {fy_bolt:.1f} MPa (expected)")
        w("# ============================================================")
    else:
        w("# Material values: NOMINAL (characteristic values for design)")
    
    w(f"# Concrete02: fc={fc:.2f} MPa")
    lam = 0.05  # lambda parameter for Concrete02
    w(f"uniaxialMaterial Concrete02 1 {fc:.6g} {epsc0:.6g} {fcu:.6g} {epscu:.6g} {lam:.6g} {ft:.6g} {Ets:.6g}")

    # Steel02 materials (use unified R0, cR1, cR2 from materials section)
    w(f"uniaxialMaterial Steel02 2 {fy_rebar:.6g} {Es_rebar:.6g} {b_rebar:.6g} {R0:.6g} {cR1:.6g} {cR2:.6g}")
    w(f"uniaxialMaterial Steel02 102 {fy_plate:.6g} {Es_plate:.6g} {b_plate:.6g} {R0:.6g} {cR1:.6g} {cR2:.6g}")
    w("")


    Gc = Ec / (2.0 * (1.0 + max(nu_c, 1e-6)))

    

    def get_rebar_params(reb_dict, section="hogging"):
        """Extract rebar parameters from nested or flat structure."""
        # Try nested structure first
        sec_data = reb_dict.get(section, {})
        if sec_data:
            top_layers = sec_data.get("top_layers", [])
            bot_layers = sec_data.get("bottom_layers", [])
            
            n_top = sum(layer.get("n", 0) for layer in top_layers) 
            n_bot = sum(layer.get("n", 0) for layer in bot_layers) 
            dia_top = top_layers[0].get("dia") 
            dia_bot = bot_layers[0].get("dia") 
            
            # Rebar lengths
            length_mm = float(sec_data.get("length_mm"))
            comp_len_mm = float(sec_data.get("comp_len_mm"))
        else:
            # Try flat structure
            n_top = int(reb_dict.get("n_top"))
            n_bot = int(reb_dict.get("n_bot"))
            dia_top = float(reb_dict.get("dia_top"))
            dia_bot = float(reb_dict.get("dia_bot"))
          
        
        return n_top, n_bot, dia_top, dia_bot, length_mm, comp_len_mm
    
    # Use hogging section for the joint region (negative moment)
    n_bars_top_hog, n_bars_bot_hog, dia_top_hog, dia_bot_hog, hog_len, hog_comp_len = get_rebar_params(reb, "hogging")
    # Use sagging section for midspan (positive moment)
    n_bars_top_sag, n_bars_bot_sag, dia_top_sag, dia_bot_sag, sag_len, sag_comp_len = get_rebar_params(reb, "sagging")
    
    # If sagging not defined separately, use same as hogging but swapped
    if n_bars_top_sag == 0 and n_bars_bot_sag == 0:
        n_bars_top_sag = n_bars_bot_hog
        n_bars_bot_sag = n_bars_top_hog
        dia_top_sag = dia_bot_hog
        dia_bot_sag = dia_top_hog
    
    # Hogging section areas
    As_top_hog = math.pi * (dia_top_hog**2) / 4.0
    As_bot_hog = math.pi * (dia_bot_hog**2) / 4.0
    
    # Sagging section areas
    As_top_sag = math.pi * (dia_top_sag**2) / 4.0
    As_bot_sag = math.pi * (dia_bot_sag**2) / 4.0
    
    # Bar positions for hogging
    y_top_hog = h/2.0 - cover - dia_top_hog/2.0
    y_bot_hog = -h/2.0 + cover + dia_bot_hog/2.0
    z_start_hog = -b/2.0 + cover + max(dia_top_hog, dia_bot_hog)/2.0
    z_end_hog = b/2.0 - cover - max(dia_top_hog, dia_bot_hog)/2.0
    
    # Bar positions for sagging
    y_top_sag = h/2.0 - cover - dia_top_sag/2.0
    y_bot_sag = -h/2.0 + cover + dia_bot_sag/2.0
    z_start_sag = -b/2.0 + cover + max(dia_top_sag, dia_bot_sag)/2.0
    z_end_sag = b/2.0 - cover - max(dia_top_sag, dia_bot_sag)/2.0
    
    # Calculate fiber divisions for plates
    nDivY_side = max(20, int(round(h / 20.0)))
    nDivT_side = max(3, int(round(t_side / 3.0))) if t_side > 0 else 3
    nDivT_top = max(3, int(round(t_top / 3.0))) if t_top > 0 else 3
    nDivZ_top = max(10, int(round(bp / 25.0))) if bp > 0 else 10
    
    
    
    w("# SECTION 10: HOGGING (with plate)")
    w(f"section Fiber 10 -GJ {GJ_rc:.6g} {{")
    w(f"  patch rect 1 {nfY} {nfZ} {-h/2:.6g} {-b/2:.6g} {h/2:.6g} {b/2:.6g}")
    if n_bars_top_hog > 0:
        w(f"  layer straight 2 {n_bars_top_hog} {As_top_hog:.6g} {y_top_hog:.6g} {z_start_hog:.6g} {y_top_hog:.6g} {z_end_hog:.6g}")
    if n_bars_bot_hog > 0:
        w(f"  layer straight 2 {n_bars_bot_hog} {As_bot_hog:.6g} {y_bot_hog:.6g} {z_start_hog:.6g} {y_bot_hog:.6g} {z_end_hog:.6g}")
    w("}")
    w("")

    w("# SECTION 15: Transition (no top rebar)")
    w(f"section Fiber 15 -GJ {GJ_rc:.6g} {{")
    w(f"  patch rect 1 {nfY} {nfZ} {-h/2:.6g} {-b/2:.6g} {h/2:.6g} {b/2:.6g}")
    if n_bars_bot_sag > 0:
        w(f"  layer straight 2 {n_bars_bot_sag} {As_bot_sag:.6g} {y_bot_sag:.6g} {z_start_sag:.6g} {y_bot_sag:.6g} {z_end_sag:.6g}")
    w("}")
    w("")

    w("# SECTION 20: SAGGING")
    w(f"section Fiber 20 -GJ {GJ_rc:.6g} {{")
    w(f"  patch rect 1 {nfY} {nfZ} {-h/2:.6g} {-b/2:.6g} {h/2:.6g} {b/2:.6g}")
    if n_bars_top_sag > 0:
        w(f"  layer straight 2 {n_bars_top_sag} {As_top_sag:.6g} {y_top_sag:.6g} {z_start_sag:.6g} {y_top_sag:.6g} {z_end_sag:.6g}")
    if n_bars_bot_sag > 0:
        w(f"  layer straight 2 {n_bars_bot_sag} {As_bot_sag:.6g} {y_bot_sag:.6g} {z_start_sag:.6g} {y_bot_sag:.6g} {z_end_sag:.6g}")
    w("}")
    w("")

    w("# SECTION 25: No bottom rebar")
    w(f"section Fiber 25 -GJ {GJ_rc:.6g} {{")
    w(f"  patch rect 1 {nfY} {nfZ} {-h/2:.6g} {-b/2:.6g} {h/2:.6g} {b/2:.6g}")
    if n_bars_top_sag > 0:
        w(f"  layer straight 2 {n_bars_top_sag} {As_top_sag:.6g} {y_top_sag:.6g} {z_start_sag:.6g} {y_top_sag:.6g} {z_end_sag:.6g}")
    w("}")
    w("")

    w("# SECTION 11: HOGGING (without plate)")
    w(f"section Fiber 11 -GJ {GJ_rc:.6g} {{")
    w(f"  patch rect 1 {nfY} {nfZ} {-h/2:.6g} {-b/2:.6g} {h/2:.6g} {b/2:.6g}")
    if n_bars_top_hog > 0:
        w(f"  layer straight 2 {n_bars_top_hog} {As_top_hog:.6g} {y_top_hog:.6g} {z_start_hog:.6g} {y_top_hog:.6g} {z_end_hog:.6g}")
    if n_bars_bot_hog > 0:
        w(f"  layer straight 2 {n_bars_bot_hog} {As_bot_hog:.6g} {y_bot_hog:.6g} {z_start_hog:.6g} {y_bot_hog:.6g} {z_end_hog:.6g}")
    w("}")
    w("")

    w("# SECTION 40: JOINT (no rebar)")
    w(f"section Fiber 40 -GJ {GJ_rc:.6g} {{")
    w(f"  patch rect 1 {nfY} {nfZ} {-h/2:.6g} {-b/2:.6g} {h/2:.6g} {b/2:.6g}")
    w("}")
    w("")

   
    

    
    
    # ---- Section aliases for dispBeamColumn ----
    # dispBeamColumn uses section tag directly (not beamIntegration)
    w("# Section aliases for dispBeamColumn (direct section reference)")
    if include_shear:
        w("# Using aggregated sections with shear")
        w("# Note: dispBeamColumn uses base fiber sections directly")
    # For dispBeamColumn, we reference the base fiber sections directly
    w("# For dispBeamColumn: secTag 10 -> Hogging, secTag 20 -> Sagging")
    w("")

    w(f'recorder Node -file "$resultsDir/forensic/support_rotation_Rx.out" -time -node {nMS} -dof 4 disp')
    w("")

    # ---- RC Elements ----
    w("# RC span elements")
    ele = 1000
    rc_xs = sorted(rc_nodes.keys())
    
    # Hogging zone length (from input as ratio of L_clear, or absolute if > 1)
    if hog_zone_ratio <= 1.0:
        hog_zone_len = L_clear * hog_zone_ratio
    else:
        hog_zone_len = hog_zone_ratio  # absolute value in mm
    
    # Store element info for M-phi recorders
    rc_element_info: List[Dict] = []  # list of {ele_tag, xa, xb, xc, is_hogging}
    
    # Midspan positions for sagging element selection
    xMidL = (xL_end + xJL) / 2.0
    xMidR = (xJR + xR_end) / 2.0
    
    # Track elements for M-phi recorders
    hog_ele_L = None
    hog_ele_R = None
    hog_ele_L_dist = float('inf')  # Distance to support for closest hogging element
    hog_ele_R_dist = float('inf')
    sag_ele_L = None
    sag_ele_R = None
    
    # Face-adjacent RC elements (for reliable joint/plate-end sensing)
    hog_ele_L_face = None   # RC element ending at xJL (joint face)
    hog_ele_R_face = None   # RC element starting at xJR (joint face)
    plate_end_ele_L = None  # RC element adjacent to left plate end (xP0)
    plate_end_ele_R = None  # RC element adjacent to right plate end (xP1)
    # Monitoring (Minimal but examiner-proof): right-span element tags used to read *actual* FE moments
   
    mon_ele_P0R = None
    mon_ele_P1R = None
    mon_ele_SR  = None
    sag_ele_L_xc = 1e9
    sag_ele_R_xc = 1e9
    
    for xa, xb in zip(rc_xs[:-1], rc_xs[1:]):
        a = float(xa); bxx = float(xb)
        
        na = rc_nodes.get(round(a,6))
        nb = rc_nodes.get(round(bxx,6))
        if na is None or nb is None or na == nb:
            continue
        
        # Determine section type based on location
        xc = (a + bxx) / 2.0  # element center
        
        # element dispBeamColumn $eleTag $iNode $jNode $numIntgrPts $secTag $transfTag
        num_ips = 5  # 5 integration points for good accuracy
        
        
        rebar_cutoff = 40.0  # mm - all rebar cut within this distance from support
        sag_start_offset = 25.0  # mm - bottom rebar starts 25mm from beam start
        dist_to_support = abs(xc - xM)
        
        # Check if inside plate zone
        in_plate_zone = (xc >= xP0) and (xc <= xP1)
        
        # Check if hogging rebar exists at this location (within hog_len from support, outside 40mm)
        has_top_rebar = (dist_to_support >= rebar_cutoff) and (dist_to_support <= hog_len) if hog_len > 0 else False
        
        
        if bottom_rebar_gap > 0:
            # Calculate discontinuity zone at middle support
            discontinuity_start = xM - bottom_rebar_gap / 2.0
            discontinuity_end = xM + bottom_rebar_gap / 2.0
            in_discontinuity = (discontinuity_start <= xc <= discontinuity_end)
            
            # Bottom rebar exists if:
            # 1. Within beam span (with offset from ends)
            # 2. NOT in discontinuity zone at middle support
            has_bottom_rebar = (
                (xc >= (x0 + sag_start_offset)) and 
                (xc <= (xEnd - sag_start_offset)) and
                not in_discontinuity  # ← Exclude discontinuity zone
            )
        else:
            # No discontinuity (legacy/continuous)
            has_bottom_rebar = (xc >= (x0 + sag_start_offset)) and (xc <= (xEnd - sag_start_offset))
        
        # Select section based on location and rebar presence
        if dist_to_support < rebar_cutoff:
            # Within 40mm of middle support - NO REBAR, only plate (Section 40)
            sec_tag = 140 if include_shear else 40
        elif in_plate_zone:
            # Inside plate zone
            if has_top_rebar:
                # Plate + top rebar + bottom rebar (Section 10)
                sec_tag = 110 if include_shear else 10
            else:
                # Plate + bottom rebar only (Section 15)
                sec_tag = 115 if include_shear else 15
        else:
            # Outside plate zone
            if has_top_rebar:
                # Hogging zone outside plate: top rebar (tension) + bottom rebar (compression)
                # Section 11: Hogging without plate
                sec_tag = 111 if include_shear else 11
            elif has_bottom_rebar:
                # Sagging zone: bottom rebar (tension) + top rebar (compression)
                sec_tag = 120 if include_shear else 20
            else:
                # Near end supports: no bottom rebar yet (within 25mm)
                sec_tag = 125 if include_shear else 25
        
        w(f"element dispBeamColumn {ele} {na} {nb} {num_ips} {sec_tag} 1")
        
        # Store for M-phi recorder selection
        rc_element_info.append({
            "ele_tag": ele,
            "xa": a,
            "xb": bxx,
            "xc": xc,
            "has_top_rebar": has_top_rebar,
            "has_bottom_rebar": has_bottom_rebar,
            "in_plate_zone": in_plate_zone,
            "na": na,
            "nb": nb,
        })
        
        # Select elements for M-phi recorders
        is_hogging = dist_to_support < hog_len if hog_len > 0 else False
        # Hogging: element CLOSEST to support (where moment is maximum)
        # But must have rebar (not Section 40/140)
        if is_hogging and dist_to_support >= rebar_cutoff:  # Has rebar (outside 40mm)
            if xc < xM:  # left span
                if hog_ele_L is None or dist_to_support < hog_ele_L_dist:
                    hog_ele_L = ele
                    hog_ele_L_dist = dist_to_support
            else:  # right span
                if hog_ele_R is None or dist_to_support < hog_ele_R_dist:
                    hog_ele_R = ele
                    hog_ele_R_dist = dist_to_support
        elif not is_hogging:
            # Sagging: element closest to midspan
            if xc < xM:  # left span
                if abs(xc - xMidL) < abs(sag_ele_L_xc - xMidL):
                    sag_ele_L = ele
                    sag_ele_L_xc = xc
            else:  # right span
                if abs(xc - xMidR) < abs(sag_ele_R_xc - xMidR):
                    sag_ele_R = ele
                    sag_ele_R_xc = xc
        
        ele += 1
    

    
    # Target locations (fixed coordinates)
    target_P0R = xJR       # Joint face (right)
    target_P1R = xP1       # End of plate (right)
    target_SR = xLoadR     # Load point (right midspan)
    target_JL = xJL        # Joint face (left)
    target_P0L = xP0       # End of plate (left)
    
    # Initialize with large distances
    dist_P0R = float('inf')
    dist_P1R = float('inf')
    dist_SR = float('inf')
    dist_JL = float('inf')
    dist_P0L = float('inf')
    
    # Find closest elements
    for info in rc_element_info:
        ele_tag = info["ele_tag"]
        xa = info["xa"]
        xb = info["xb"]
        xc = info["xc"]
        
        # P0R: element that STARTS closest to xJR (joint face right)
        if xa > xJR - 1.0:  # Only right span elements
            d = abs(xa - target_P0R)
            if d < dist_P0R:
                dist_P0R = d
                mon_ele_P0R = ele_tag
                hog_ele_R_face = ele_tag
        
        # P1R: element that STARTS closest to xP1 (plate end right)
        if xa > xJR - 1.0:
            d = abs(xa - target_P1R)
            if d < dist_P1R:
                dist_P1R = d
                mon_ele_P1R = ele_tag
                plate_end_ele_R = ele_tag
        
        # SR: element whose CENTER is closest to xLoadR (load point)
        if xa > xJR - 1.0:
            d = abs(xc - target_SR)
            if d < dist_SR:
                dist_SR = d
                mon_ele_SR = ele_tag
        
        # JL: element that ENDS closest to xJL (joint face left)
        if xb < xJL + 1.0:  # Only left span elements
            d = abs(xb - target_JL)
            if d < dist_JL:
                dist_JL = d
                hog_ele_L_face = ele_tag
        
        # P0L: element that ENDS closest to xP0 (plate end left)
        if xb < xJL + 1.0:
            d = abs(xb - target_P0L)
            if d < dist_P0L:
                dist_P0L = d
                plate_end_ele_L = ele_tag
    
    w("")
    w(f"# Monitoring elements (CLOSEST to target - mesh independent):")
    w(f"#   P0R (joint face): ele {mon_ele_P0R}, target x={target_P0R:.1f}, dist={dist_P0R:.2f} mm")
    w(f"#   P1R (plate end):  ele {mon_ele_P1R}, target x={target_P1R:.1f}, dist={dist_P1R:.2f} mm")
    w(f"#   SR  (load point): ele {mon_ele_SR}, target x={target_SR:.1f}, dist={dist_SR:.2f} mm")
    w(f"# M-phi elements: hog_L={hog_ele_L}, hog_R={hog_ele_R}, sag_L={sag_ele_L}, sag_R={sag_ele_R}")
    w("")


    
    w("# ============================================================")
    w("# PLATE U-SHAPE: 3 SEPARATE PLATES")
    w("# ============================================================")
    
    # --- Spine node locations (at plate centroids) ---
    # Top plate: Y = h/2 + t_top/2, Z = 0
    yTop_surf = h / 2.0                   # Top surface of concrete beam
    yTop = yTop_surf + t_top / 2.0        # Centroid of top plate
    zTop = 0.0
    
    # Left side plate: Y = 0 (mid-height), Z = -b/2 - t_side/2
    yL = 0.0
    zL = -b / 2.0 - t_side / 2.0
    
    # Right side plate: Y = 0 (mid-height), Z = +b/2 + t_side/2
    yR = 0.0
    zR = +b / 2.0 + t_side / 2.0
    
    # --- Bolt/Anchor surface locations (inner face of side plates) ---
    # Bolts connect at the inner surface of side plates (touching concrete)
    zL_bolt_surface = -b / 2.0   # Inner face of left side plate
    zR_bolt_surface = +b / 2.0   # Inner face of right side plate
    
    w(f"# Top plate spine: Y = {yTop:.2f}, Z = {zTop:.2f}")
    w(f"# Left side plate spine: Y = {yL:.2f}, Z = {zL:.2f}")
    w(f"# Right side plate spine: Y = {yR:.2f}, Z = {zR:.2f}")
    w("")
    
    # --- Create nodes for all three plates ---
    plate_top_nodes: Dict[float,int] = {}
    plate_L_nodes: Dict[float,int] = {}
    plate_R_nodes: Dict[float,int] = {}
    
    for x in xp:
        nt = new_tag()
        nl = new_tag()
        nr = new_tag()
        plate_top_nodes[round(x,6)] = nt
        plate_L_nodes[round(x,6)] = nl
        plate_R_nodes[round(x,6)] = nr
        
        # Create nodes at plate centroids
        wn(nt, x, yTop, zTop)   # Top plate node
        wn(nl, x, yL, zL)       # Left side plate node
        wn(nr, x, yR, zR)       # Right side plate node
    
    w("")
    w("# --- Rigid links at welded corners (U-shape connection) ---")
    w("# The three plates are welded together at the top corners")
    
    # Corner connection points (where plates meet)
    # Top-Left corner: Y = h/2, Z = -b/2
    # Top-Right corner: Y = h/2, Z = +b/2
    
    for x in xp:
        nt = plate_top_nodes[round(x,6)]
        nl = plate_L_nodes[round(x,6)]
        nr = plate_R_nodes[round(x,6)]
        
        # Create corner nodes for rigid link connections
        # Top-Left corner
        n_corner_TL = new_tag()
        wn(n_corner_TL, x, h/2.0, -b/2.0)
        
        # Top-Right corner  
        n_corner_TR = new_tag()
        wn(n_corner_TR, x, h/2.0, +b/2.0)
        
        # Rigid links: each plate spine to its corner
        w(f"rigidLink beam {nt} {n_corner_TL}  ;# Top plate to left corner")
        w(f"rigidLink beam {nt} {n_corner_TR}  ;# Top plate to right corner")
        w(f"rigidLink beam {nl} {n_corner_TL}  ;# Left plate to left corner")
        w(f"rigidLink beam {nr} {n_corner_TR}  ;# Right plate to right corner")
    
    w("")
    
    # =========================================================
    # PLATE MATERIAL (Steel02 only)
    # =========================================================
    w("# --- Plate steel material ---")
    mat_plate = 300
    
    w("# Plate steel: Steel02")
    w(f"uniaxialMaterial Steel02 {mat_plate} {fy_plate:.6g} {Es_plate:.6g} {b_plate:.6g} {R0:.6g} {cR1:.6g} {cR2:.6g}")
    w("")
    
    # =========================================================
    # FIBER SECTIONS (One for each plate)
    # =========================================================
    G_plate = Es_plate / (2.0 * (1.0 + 0.30))
    
    # --- Section 50: TOP PLATE ---
    # Dimensions: thickness = t_top, width = bp
    # Local coords: y from -t_top/2 to +t_top/2, z from -bp/2 to +bp/2
    sec_top = 50
    a_top = max(bp, t_top)
    b_top_rect = min(bp, t_top)
    ratio_top = (b_top_rect / a_top) if a_top > 0 else 0.0
    J_top = (a_top * (b_top_rect**3) / 3.0) * (1.0 - 0.63*ratio_top + 0.052*(ratio_top**5)) if a_top > 0 else 1.0
    GJ_top = max(1.0, G_plate * J_top)
    
    nDivY_top = max(2, int(round(t_top / 2.0)))
    nDivZ_top = max(10, int(round(bp / 15.0)))
    
    w(f"# SECTION 50: TOP PLATE (t={t_top}, w={bp})")
    w(f"section Fiber {sec_top} -GJ {GJ_top:.6g} {{")
    w(f"    patch rect {mat_plate} {nDivY_top} {nDivZ_top} {-t_top/2.0:.6g} {-bp/2.0:.6g} {t_top/2.0:.6g} {bp/2.0:.6g}")
    w("}")
    w("")
    
    # --- Section 51: LEFT SIDE PLATE ---
    # Dimensions: height = h, thickness = t_side
    # CORRECTED: With geomTransf 3 (0 1 0), local z -> global Y, local y -> global -Z
    # So section y = thickness (in global Z direction), section z = height (in global Y direction)
    sec_left = 51
    a_left = max(h, t_side)
    b_left_rect = min(h, t_side)
    ratio_left = (b_left_rect / a_left) if a_left > 0 else 0.0
    J_left = (a_left * (b_left_rect**3) / 3.0) * (1.0 - 0.63*ratio_left + 0.052*(ratio_left**5)) if a_left > 0 else 1.0
    GJ_left = max(1.0, G_plate * J_left)
    
    # CORRECTED: nDivY for thickness, nDivZ for height
    nDivY_side = max(2, int(round(t_side / 2.0)))   # thickness divisions
    nDivZ_side = max(10, int(round(h / 15.0)))      # height divisions
    
    w(f"# SECTION 51: LEFT SIDE PLATE (h={h}, t={t_side})")
    w(f"#   CORRECTED: section y = thickness (global Z), section z = height (global Y)")
    w(f"section Fiber {sec_left} -GJ {GJ_left:.6g} {{")
    # CORRECTED: y from -t_side/2 to +t_side/2 (thickness), z from -h/2 to +h/2 (height)
    w(f"    patch rect {mat_plate} {nDivY_side} {nDivZ_side} {-t_side/2.0:.6g} {-h/2.0:.6g} {t_side/2.0:.6g} {h/2.0:.6g}")
    w("}")
    w("")
    
    # --- Section 52: RIGHT SIDE PLATE ---
    # Same dimensions as left side plate (CORRECTED orientation)
    sec_right = 52
    GJ_right = GJ_left  # Same as left
    
    w(f"# SECTION 52: RIGHT SIDE PLATE (h={h}, t={t_side})")
    w(f"#   CORRECTED: section y = thickness (global Z), section z = height (global Y)")
    w(f"section Fiber {sec_right} -GJ {GJ_right:.6g} {{")
    # CORRECTED: y from -t_side/2 to +t_side/2 (thickness), z from -h/2 to +h/2 (height)
    w(f"    patch rect {mat_plate} {nDivY_side} {nDivZ_side} {-t_side/2.0:.6g} {-h/2.0:.6g} {t_side/2.0:.6g} {h/2.0:.6g}")
    w("}")
    w("")
    
    # =========================================================
    # BEAM ELEMENTS FOR EACH PLATE
    # =========================================================
    w("# --- Beam elements for plates ---")
    
    ele_plate = 20000
    xs_p = sorted(plate_top_nodes.keys())
    
    # Track element crossing mid-support
    ele_plate_mid = None
    
    # Geometric transformation for plates
    w("geomTransf PDelta 2 0 0 1  ;# For top plate (local z = global Z)")
    w("geomTransf PDelta 3 0 1 0  ;# For side plates (local z = global Y)")
    w("")
    
    # --- TOP PLATE ELEMENTS ---
    w("# Top plate elements")
    for xa, xb in zip(xs_p[:-1], xs_p[1:]):
        na = plate_top_nodes[xa]
        nb = plate_top_nodes[xb]
        
        if (xa <= xM + 1e-6) and (xb >= xM - 1e-6):
            ele_plate_mid = ele_plate
        
        w(f"element dispBeamColumn {ele_plate} {na} {nb} 5 {sec_top} 2")
        ele_plate += 1
    
    w("")
    
    # --- LEFT SIDE PLATE ELEMENTS ---
    w("# Left side plate elements")
    for xa, xb in zip(xs_p[:-1], xs_p[1:]):
        na = plate_L_nodes[xa]
        nb = plate_L_nodes[xb]
        w(f"element dispBeamColumn {ele_plate} {na} {nb} 5 {sec_left} 3")
        ele_plate += 1
    
    w("")
    
    # --- RIGHT SIDE PLATE ELEMENTS ---
    w("# Right side plate elements")
    for xa, xb in zip(xs_p[:-1], xs_p[1:]):
        na = plate_R_nodes[xa]
        nb = plate_R_nodes[xb]
        w(f"element dispBeamColumn {ele_plate} {na} {nb} 5 {sec_right} 3")
        ele_plate += 1
    
    w("")
    

    w("# Plate-concrete connection: via bolts/anchors only")
    w("")
    
    w("# Concrete surface nodes + fasteners")
    def rc_ref_node_for_x(x: float) -> int:
        key = round(x, 6)
        if key in rc_nodes:
            return rc_nodes[key]
        return rc_nodes[round(xM, 6)]


    w("# WEB BOLTS: Rigid connection model (simplified)")
    w("# Bolts provide rigid link between plate and concrete at bolt locations")
    w(f"#   Bolt diameter = {d_web:.1f} mm")
    w(f"#   Number of bolts per row: pattern = {web_pat}")
    w("")
    
    mat_contact_normal = None
    mat_contact_friction_x = None
    mat_contact_friction_y = None
    
    if contact_enabled:
        # Contact stiffness parameters
        k_contact_normal = float(contact_params.get("k_normal", 1e6))  # N/mm (very stiff)
        mu_contact = float(contact_params.get("friction_coef", 0.4))  # 0.3-0.6 typical
        k_contact_tangent = float(contact_params.get("k_tangent", 1e5))  # N/mm
        gap_tol = float(contact_params.get("gap_tolerance", 0.0))  # mm (0 = just touching)
        
        w(f"# ============================================================")
        w(f"# CONTACT MATERIALS (Plate-Concrete Interface)")
        w(f"# ============================================================")
        w(f"# Purpose: Prevent plate penetration + provide friction")
        w(f"#")
        w(f"# NORMAL direction (Y): Compression-only (ElasticPPGap)")
        w(f"#   - gap > 0 → no force (separation allowed)")
        w(f"#   - gap ≤ 0 → compression spring (contact active)")
        w(f"#   - k_normal = {k_contact_normal:.0f} N/mm (very stiff)")
        w(f"#")
        w(f"# TANGENTIAL direction (X, Z): Friction model")
        w(f"#   - μ_contact = {mu_contact:.2f} (steel-concrete)")
        w(f"#   - F_friction = μ × N_normal (Coulomb friction)")
        w(f"#   - k_tangent = {k_contact_tangent:.0f} N/mm")
        w(f"#")
        w(f"# Gap tolerance = {gap_tol:.4f} mm (initial gap)")
        w(f"")
        
        # Material IDs
        mat_contact_normal = 6200
        mat_contact_friction_x = 6201
        mat_contact_friction_y = 6202
        
        # 1. NORMAL CONTACT (Y): Compression-only using ElasticPPGap
        E_gap = k_contact_normal
        Fy_gap = 1e10
        gap_val = gap_tol
        damage_val = 0.0
        
        w(f"# Normal contact (Y): Compression-only (prevents penetration)")
        w(f"uniaxialMaterial ElasticPPGap {mat_contact_normal} {E_gap:.1f} {Fy_gap:.1f} {gap_val:.6f} {damage_val:.1f}")
        w(f"")
        
        # 2. TANGENTIAL FRICTION (X, Z)
        N_assumed = 10000.0  # N (assumed normal force for friction calculation)
        F_friction_max = mu_contact * N_assumed  # N
        b_friction = 0.001  # Very low hardening
        
        w(f"# Tangential friction (X, Z): Elastic-plastic friction model")
        w(f"# Assumed normal force N ≈ {N_assumed:.0f} N")
        w(f"# Friction capacity F_max = μ × N = {mu_contact:.2f} × {N_assumed:.0f} = {F_friction_max:.0f} N")
        w(f"")
        
        w(f"# Friction X-direction")
        w(f"uniaxialMaterial Steel01 {mat_contact_friction_x} {F_friction_max:.1f} {k_contact_tangent:.1f} {b_friction}")
        w(f"")
        
        w(f"# Friction Z-direction (same as X)")
        w(f"uniaxialMaterial Steel01 {mat_contact_friction_y} {F_friction_max:.1f} {k_contact_tangent:.1f} {b_friction}")
        w(f"")
        
        w(f"# Contact materials created:")
        w(f"#   mat_contact_normal = {mat_contact_normal} (Y: compression-only)")
        w(f"#   mat_contact_friction_x = {mat_contact_friction_x} (X: friction)")
        w(f"#   mat_contact_friction_y = {mat_contact_friction_y} (Z: friction)")
        w(f"")
    # End contact materials section

    # Optional rupture/cutoff model: wrap bolt/anchor springs with MinMax so they "snap" after large ductility.
    rupture = (params.get("analysis", {}) or {}).get("rupture", {}) or {}
    enable_minmax = bool(rupture.get("enable_minmax", False))
    try:
        mu = float(rupture.get("mu", 50.0) or 50.0)
    except Exception:
        mu = 50.0
    try:
        u_floor = float(rupture.get("u_floor_mm", 5.0) or 5.0)
    except Exception:
        u_floor = 5.0

    def _wrap_minmax(mat_tag: int, k0: float, fy0: float, new_tag: int) -> int:
        """Wrap an existing uniaxialMaterial with MinMax using displacement limits (mm)."""
        if (not enable_minmax) or (k0 <= 0) or (fy0 <= 0):
            return mat_tag
        uy = abs(float(fy0)) / max(abs(float(k0)), 1.0e-12)  # mm
        uult = max(mu * uy, u_floor)
        w(f"uniaxialMaterial MinMax {new_tag} {mat_tag} -min {-uult:.6g} -max {uult:.6g}")
        return new_tag


    # ✅ Web bolts now use rigidLink 

    # Keep ids for key result points (already guaranteed earlier)
    w(f"# Control node: {ctl_node} at x={ctl_x:.6g}")
    w(f"# Load nodes: nLoadL={nLoadL} at x={xLoadL:.6g}, nLoadR={nLoadR} at x={xLoadR:.6g}")
    w("")

    node_ids.update({"nLoadL": nLoadL, "nLoadR": nLoadR, "ctl_node": ctl_node})


    if guided_loading:
        w("# Guided loading: lock Ux and Uz at active load point(s) and at control node; allow Uy only.")
        guided_nodes = set()
        if load_span in ("Left", "Both"):
            guided_nodes.add(nLoadL)
        if load_span in ("Right", "Both"):
            guided_nodes.add(nLoadR)
        guided_nodes.add(ctl_node)
        for nn in sorted(guided_nodes):
            # lock Ux and Uz permanently (translations only); Uy free; rotations free
            w(f"fix {nn} 1 0 1 0 0 0")
        w("")

    # Generate web bolts (rigidLink connections)
    web_bolt_count = 0
    first_row_x_L = max((xx for xx, _ in web_rows if xx < xJL), default=None)
    first_row_x_R = min((xx for xx, _ in web_rows if xx > xJR), default=None)
    tol_firstrow = 1e-6
    for x, nmult in web_rows:
        is_first_row = ((first_row_x_L is not None and abs(x - first_row_x_L) < tol_firstrow) or
                        (first_row_x_R is not None and abs(x - first_row_x_R) < tol_firstrow))
        # y positions symmetric around 0
        y_offs = symmetric_offsets(nmult, gage_y)
        y_vals = [0.0 + dy for dy in y_offs]
        y_vals = trim_symmetric_about_center(y_vals, 0.0, y_min_bolt, y_max_bolt)
        if not y_vals:
            continue

        for yb in y_vals:
            for z_bolt in (zL_bolt_surface, zR_bolt_surface):
                # Plate bolt node (already part of U rigid assembly? no, create local node and rigidLink to side spine at same x)
                # Use the side spine node at that x as master:
                master = plate_L_nodes.get(round(x,6)) if z_bolt < 0 else plate_R_nodes.get(round(x,6))
                if master is None:
                    continue
                nP = new_tag()
                wn(nP, x, yb, z_bolt)
                w(f"rigidLink beam {master} {nP}")

                # Concrete surface node at same coordinate, tied to RC centerline
                nC = new_tag()
                wn(nC, x, yb, z_bolt)
                nRC = rc_ref_node_for_x(x)
                w(f"rigidLink beam {nRC} {nC}")

                # ✅ SIMPLIFIED: Rigid link at bolt location
                # البراغي = نقاط ربط صلبة بين الصفيحة والخرسانة
                w(f"rigidLink beam {nC} {nP}  ;# Web bolt at x={x:.1f}")

                web_bolt_count += 1
    # Diagnostic: count web bolts to catch 'plate floating' early
    w(f"puts \"DIAG: web bolts generated = {web_bolt_count}\"")
    if web_bolt_count == 0:
        w('puts "!!! WARNING: web bolts count is ZERO -> plate may be floating (expect singular stiffness at Step 0). Check connector inputs (edge distances/spacing)."')
    w("")
    

    
    if contact_enabled and (mat_contact_normal is not None):
        w("")
        w("# ============================================================")
        w("# CONTACT ELEMENTS: Plate-Concrete Interface")
        w("# ============================================================")
        w("# Purpose: Prevent penetration + provide friction")
        w("#")
        w("# Contact points:")
        w("#   - Distributed along plate length (xP0 to xP1)")
        w("#   - At concrete-plate interface (Y=0, Z=±b/2)")
        w("#   - Springs in 3 directions (X, Y, Z)")
        w("#")
        w("# Materials:")
        w(f"#   Normal (Y): mat {mat_contact_normal} (compression-only)")
        w(f"#   Tangent X: mat {mat_contact_friction_x} (friction)")
        w(f"#   Tangent Z: mat {mat_contact_friction_y} (friction)")
        w("")
        
        # Contact point spacing
        contact_spacing = float(contact_params.get("spacing", 100.0))  # mm
        
        # Element tag counter for contact elements
        e_fast = 30000
        
        # Generate contact points along plate length
        x_contact_start = xP0 + 10.0  # Small offset from plate start
        x_contact_end = xP1 - 10.0    # Small offset from plate end
        n_contact = max(int((x_contact_end - x_contact_start) / contact_spacing), 3)
        x_contacts = [x_contact_start + i * (x_contact_end - x_contact_start) / (n_contact - 1)
                     for i in range(n_contact)]
        
        contact_count = 0
        contact_elem_tags = []
        
        for xc in x_contacts:
            # Left side plate contact (Z < 0)
            # Plate node on left side spine
            master_L = plate_L_nodes.get(round(xc, 6))
            if master_L is not None:
                # Contact point at concrete interface (Y=0, Z=-b/2)
                nP_L = new_tag()
                yc = 0.0  # At concrete-plate interface
                zc = -b/2.0  # Left side
                wn(nP_L, xc, yc, zc)
                w(f"rigidLink beam {master_L} {nP_L}")
                
                # Concrete node at same location
                nC_L = new_tag()
                wn(nC_L, xc, yc, zc)
                nRC = rc_ref_node_for_x(xc)
                w(f"rigidLink beam {nRC} {nC_L}")
                
                # Contact spring element
                # dir 1 (X): friction_x, dir 2 (Y): normal (compression-only), dir 3 (Z): friction_z
                contact_tag = e_fast
                w(f"element zeroLength {contact_tag} {nP_L} {nC_L} -mat {mat_contact_friction_x} {mat_contact_normal} {mat_contact_friction_y} -dir 1 2 3")
                contact_elem_tags.append(contact_tag)
                e_fast += 1
                contact_count += 1
            
            # Right side plate contact (Z > 0)
            master_R = plate_R_nodes.get(round(xc, 6))
            if master_R is not None:
                # Contact point at concrete interface (Y=0, Z=+b/2)
                nP_R = new_tag()
                yc = 0.0
                zc = +b/2.0  # Right side
                wn(nP_R, xc, yc, zc)
                w(f"rigidLink beam {master_R} {nP_R}")
                
                # Concrete node at same location
                nC_R = new_tag()
                wn(nC_R, xc, yc, zc)
                nRC = rc_ref_node_for_x(xc)
                w(f"rigidLink beam {nRC} {nC_R}")
                
                # Contact spring element
                contact_tag = e_fast
                w(f"element zeroLength {contact_tag} {nP_R} {nC_R} -mat {mat_contact_friction_x} {mat_contact_normal} {mat_contact_friction_y} -dir 1 2 3")
                contact_elem_tags.append(contact_tag)
                e_fast += 1
                contact_count += 1
        
        w("")
        w(f"puts \"DIAG: contact elements generated = {contact_count} (spacing = {contact_spacing:.1f}mm)\"")
        w(f"# Contact elements: {', '.join(map(str, contact_elem_tags[:5]))}... (total {contact_count})")
        w("")
        
    else:
        w("")
        w("# CONTACT ELEMENTS DISABLED")
        w("# WARNING: Plates may penetrate concrete!")
        w("")


    w("# TOP ANCHORS: Rigid connection model (simplified)")
    w("# Anchors provide rigid link between plate and concrete at anchor locations")
    w(f"#   Anchor diameter = {d_anchor:.1f} mm")
    w(f"#   Embedment = {embed:.1f} mm")
    w(f"#   Number of anchors per row: pattern = {top_pat}")
    w("")
    

    # Pick first top-anchor row on the RIGHT side (closest to joint face) for stable diagnostics
    first_top_row_x_R = min((xx for xx, _ in top_rows if xx > xJR), default=None)
    tol_firstrow_top = 1e-6

    for x, nmult in top_rows:
        z_offs = symmetric_offsets(nmult, gage_z)
        z_vals = [0.0 + dz for dz in z_offs]
        z_vals = trim_symmetric_about_center(z_vals, 0.0, z_min_anchor, z_max_anchor)
        if not z_vals:
            continue

        # master top spine node at this x
        master = plate_top_nodes.get(round(x,6))
        if master is None:
            continue

        is_first_row = (first_top_row_x_R is not None and (x > xJR - tol_firstrow_top) and abs(x - first_top_row_x_R) < tol_firstrow_top)

        for zA in z_vals:
            # Plate node at top surface
            nP = new_tag()
            wn(nP, x, yTop_surf, zA)
            w(f"rigidLink beam {master} {nP}")
            # Concrete shadow node at the SAME coordinate as the plate node
            nC = new_tag()
            wn(nC, x, yTop_surf, zA)
            nRC = rc_ref_node_for_x(x)
            w(f"rigidLink beam {nRC} {nC}")

            w(f"rigidLink beam {nC} {nP}  ;# Top anchor at x={x:.1f}")
    w("")

    # ---- Loads ----
    # SCIENTIFIC NORMALIZATION: use a reference load P_ref (N) so lambda stays O(1)
    w("timeSeries Linear 1")
    w("pattern Plain 1 1 {")
    w("  set P_ref 100000.0")  # 100 kN
    if load_span in ("Left", "Both"):
        n = rc_nodes.get(round(xLoadL,6))
        if n is not None:
            w(f"  load {n} 0.0 [expr -1.0 * $P_ref] 0.0  0.0 0.0 0.0")
    if load_span in ("Right", "Both"):
        n = rc_nodes.get(round(xLoadR,6))
        if n is not None:
            w(f"  load {n} 0.0 [expr -1.0 * $P_ref] 0.0  0.0 0.0 0.0")
    w("}")
    w("")



    # Record all node DOFs (disp=translations+rotations) and support reactions.
    w(f"set allNodes {{{' '.join(map(str, node_tags))}}}")
    support_nodes = [n for n in [nLS, mid_reac_node, nRS] if n is not None]
    w(f"set supportNodes {{{' '.join(map(str, support_nodes))}}}")
    w('recorder Node -file "$resultsDir/Node_displacements.out" -time -node {*}$allNodes -dof 1 2 3 disp')
    rot_nodes = {}
    rot_nodes["nMS"] = nMS
    _rot_mid = None
    if load_span in ("Right", "Both"):
        _rot_mid = rc_nodes.get(round(xLoadR,6))
    elif load_span in ("Left",):
        _rot_mid = rc_nodes.get(round(xLoadL,6))
    if _rot_mid is not None:
        rot_nodes["nMidspan"] = _rot_mid
        node_ids.update({"nMidspan_RC": int(_rot_mid)})
    _nP1R = rc_nodes.get(round(xP1,6))
    if _nP1R is not None:
        rot_nodes["nP1R_RC"] = _nP1R
        node_ids.update({"nP1R_RC": int(_nP1R)})
    if rot_nodes.get("nMS") is not None:
        w('recorder Node -file "$resultsDir/rot_nMS_Rz.out" -time -node %s -dof 6 disp' % rot_nodes["nMS"])
    if rot_nodes.get("nMidspan") is not None:
        w('recorder Node -file "$resultsDir/rot_midspan_Rz.out" -time -node %s -dof 6 disp' % rot_nodes["nMidspan"])
    if rot_nodes.get("nP1R_RC") is not None:
        w('recorder Node -file "$resultsDir/rot_P1R_conc_Rz.out" -time -node %s -dof 6 disp' % rot_nodes["nP1R_RC"])

    try:
        _crit_nodes = [int(nLS), int(nMS), int(nRS), int(nLoadL), int(nLoadR)]
        _crit_nodes.extend([int(nJL), int(nJR)])
        if rot_nodes.get("nP1R_RC") is not None:
            _crit_nodes.append(int(rot_nodes["nP1R_RC"]))
        w('recorder Node -file "$resultsDir/rot_critical_Rz.out" -time -node %s -dof 6 disp' % (" ".join(str(n) for n in _crit_nodes)))
    except Exception:
        pass
    w('recorder Node -file "$resultsDir/Node_forceReactions.out" -time -node {*}$supportNodes -dof 1 2 3 reaction')
    w('recorder Node -file "$resultsDir/Node_momentReactions.out" -time -node {*}$supportNodes -dof 4 5 6 reaction')
    w("")
    
    
    # ---- Visualization export (full-field) ----
    # Optional: export all node coordinates + time history of (Ux, Uy, Uz) for post-processing.
    viz_cfg = (params.get("analysis", {}) or {}).get("viz_export", {}) if isinstance(params.get("analysis", {}), dict) else {}
    viz_enabled = bool(viz_cfg.get("enabled", False))
    viz_dt = float(viz_cfg.get("dt", 0.0) or 0.0)
    if viz_enabled:
        w("")
        w("# ============================================================")
        w("# VISUALIZATION EXPORT (for Plotly 3D Interactive Viewer)")
        w("# ============================================================")
        
        # Get sorted node tags list (ensures NODE_COORDS and GLOBAL_DISP match exactly)
        w('set vizNodeTags [lsort -integer [getNodeTags]]')
        
        # Node coordinates (original / undeformed)
        w('set nodeFile [open "$resultsDir/NODE_COORDS.out" w]')
        w('puts $nodeFile "# nodeId X Y Z"')
        w('foreach n $vizNodeTags {')
        w('    set c [nodeCoord $n]')
        w('    puts $nodeFile "$n [lindex $c 0] [lindex $c 1] [lindex $c 2]"')
        w('}')
        w('close $nodeFile')
        w("")
        
        # Element connectivity
        w('set elemFile [open "$resultsDir/ELEM_CONN.out" w]')
        w('puts $elemFile "# eleId nodeI nodeJ"')
        w('foreach e [getEleTags] {')
        w('    set nds [eleNodes $e]')
        w('    if {[llength $nds] >= 2} {')
        w('        puts $elemFile "$e [lindex $nds 0] [lindex $nds 1]"')
        w('    }')
        w('}')
        w('close $elemFile')
        w("")
        
        # Full-field displacements using same node list (ensures exact correspondence)
        if viz_dt > 0.0:
            w(f'recorder Node -file "$resultsDir/GLOBAL_DISP.out" -time -dT {viz_dt:.6g} -node {{*}}$vizNodeTags -dof 1 2 3 disp')
        else:
            # Record every step
            w('recorder Node -file "$resultsDir/GLOBAL_DISP.out" -time -node {*}$vizNodeTags -dof 1 2 3 disp')
        w("# ---- END VISUALIZATION EXPORT ----")
        w("")
  
  
    # For sagging, section 3 (mid-element) is sufficient.
    hog_ele_L_use = hog_ele_L_face if hog_ele_L_face is not None else hog_ele_L
    hog_ele_R_use = hog_ele_R_face if hog_ele_R_face is not None else hog_ele_R
    if hog_ele_L_use:
        w(f'recorder Element -file "$resultsDir/mphi_hog_L_def.out" -time -ele {hog_ele_L_use} section 5 deformation')
        w(f'recorder Element -file "$resultsDir/mphi_hog_L_force.out" -time -ele {hog_ele_L_use} section 5 force')
    if hog_ele_R_use:
        w(f'recorder Element -file "$resultsDir/mphi_hog_R_def.out" -time -ele {hog_ele_R_use} section 1 deformation')
        w(f'recorder Element -file "$resultsDir/mphi_hog_R_force.out" -time -ele {hog_ele_R_use} section 1 force')
    if sag_ele_L:
        w(f'recorder Element -file "$resultsDir/mphi_sag_L_def.out" -time -ele {sag_ele_L} section 3 deformation')
        w(f'recorder Element -file "$resultsDir/mphi_sag_L_force.out" -time -ele {sag_ele_L} section 3 force')
    if sag_ele_R:
        w(f'recorder Element -file "$resultsDir/mphi_sag_R_def.out" -time -ele {sag_ele_R} section 3 deformation')
        w(f'recorder Element -file "$resultsDir/mphi_sag_R_force.out" -time -ele {sag_ele_R} section 3 force')
    # ---- Failure diagnostics recorders (bolts + mesh-invariant fiber sensors) ----
    w('file mkdir "$resultsDir/forensic"')


   
    w('file mkdir "$resultsDir/monitor"')
    if mon_ele_P0R is not None:
        w(f'recorder Element -file "$resultsDir/monitor/EleLocalForce_P0R.out" -time -ele {mon_ele_P0R} localForce')
    if mon_ele_P1R is not None:
        w(f'recorder Element -file "$resultsDir/monitor/EleLocalForce_P1R.out" -time -ele {mon_ele_P1R} localForce')
    if mon_ele_SR is not None:
        w(f'recorder Element -file "$resultsDir/monitor/EleLocalForce_SR.out" -time -ele {mon_ele_SR} localForce')

    # ---- Curvature recorders at monitoring points (section deformation) ----
    # Record section deformation at the start (i-end) integration point (section 1).
    # We will compute |kappa| in post-processing and plot κ vs P.
    if mon_ele_P0R is not None:
        w(f'recorder Element -file "$resultsDir/monitor/EleSectionDef_P0R.out" -time -ele {mon_ele_P0R} section 1 deformation')
    if mon_ele_SR is not None:
        w(f'recorder Element -file "$resultsDir/monitor/EleSectionDef_SR.out"  -time -ele {mon_ele_SR}  section 1 deformation')
    if mon_ele_P1R is not None:
        w(f'recorder Element -file "$resultsDir/monitor/EleSectionDef_P1R.out" -time -ele {mon_ele_P1R} section 1 deformation')


    # IMPORTANT: Choose element WITH rebar (not Section 40/140 which has no rebar)
    # Use hog_ele_L or hog_ele_R which are in hogging zone with rebar
    _hog_ele = hog_ele_L if hog_ele_L else hog_ele_R
    _hog_sec = 5 if hog_ele_L else 1
    
    # For sagging rebar, use sagging elements
    _sag_ele = sag_ele_L if sag_ele_L else sag_ele_R
    _sag_sec = 3  # middle integration point

    if _hog_ele:
        # Rebar: top layer at both edges (avoid symmetry trap) - HOGGING REBAR
        w(f'recorder Element -file "$resultsDir/forensic/rebar_topL_ss.out" -time -ele {_hog_ele} section {_hog_sec} fiber {y_top_hog:.6g} {z_start_hog:.6g} stressStrain')
        w(f'recorder Element -file "$resultsDir/forensic/rebar_topR_ss.out" -time -ele {_hog_ele} section {_hog_sec} fiber {y_top_hog:.6g} {z_end_hog:.6g} stressStrain')

        # Concrete: top cover fiber (proxy for crushing in hogging)
        _y_conc_top = (h/2.0) - (0.5*cover)
        w(f'recorder Element -file "$resultsDir/forensic/conc_top_ss.out" -time -ele {_hog_ele} section {_hog_sec} fiber {_y_conc_top:.6g} 0.0 stressStrain')
    
    if _sag_ele:
        # Rebar: bottom layer - SAGGING REBAR (tension in sagging)
        w(f'recorder Element -file "$resultsDir/forensic/rebar_botL_ss.out" -time -ele {_sag_ele} section {_sag_sec} fiber {y_bot_sag:.6g} {z_start_sag:.6g} stressStrain')
        w(f'recorder Element -file "$resultsDir/forensic/rebar_botR_ss.out" -time -ele {_sag_ele} section {_sag_sec} fiber {y_bot_sag:.6g} {z_end_sag:.6g} stressStrain')

    # ---- Output files (compatible names) ----
    w('set fhDispL [open "$resultsDir/disp_L.out" w]')
    w('set fhDispR [open "$resultsDir/disp_R.out" w]')
    w('set fhCurveDisp [open "$resultsDir/curve_disp.out" w]')
    w('set fhCurveLoad [open "$resultsDir/curve_load.out" w]')
    w('puts $fhDispL "# lam disp_y(mm) (down=-)"')
    w('puts $fhDispR "# lam disp_y(mm) (down=-)"')
    w('puts $fhCurveDisp "# lam disp_y(mm) (down=-) (Both=avg of midspans)"')
    w('puts $fhCurveLoad "# lam R_Ly(N) R_My(N) R_Ry(N) uLoadLx(mm) uLoadRx(mm) uLoadLz(mm) uLoadRz(mm)"')
    w("")

    # ---- Displacement Control Solver (Gold Standard for RC) ----
    w(f"set controlNode {ctl_node}")
    w("set controlDOF 2")
    w(f"set dU_init {dU:.6g}")
    w(f"set targetDisp {abs(target_disp):.6g}")
    w("")
    w("# ======================================================================")
    w("#  DISPLACEMENT CONTROL SOLVER")
    w("#  - Gold standard for reinforced concrete collapse analysis")
    w("#  - Forces displacement to increase regardless of load direction")
    w("#  - NEVER stops at peak load - continues through softening branch")
    w("#  - Ideal for ductility and plastic hinge studies")
    w("# ======================================================================")
    w("")
    w("# 1) Robust analysis configuration")
    w("constraints Transformation")
    w("numberer RCM")
    w("system UmfPack")
    w(f"set tol {tol:.6g}")
    w(f"set maxIter {max_iter:d}")

    # Select convergence test - EnergyIncr is better for softening
    _tt = (test_type or "Auto").strip().lower()
    if _tt in ("energyincr", "energy", "auto_batch", "batch"):
        w("test EnergyIncr $tol $maxIter 0")
    else:
        w("test NormDispIncr $tol $maxIter 0")
    
    # Select solution algorithm - KrylovNewton best for post-peak
    _alg = (algorithm or "Auto").strip().lower()
    if _alg in ("krylovnewton", "krylov"):
        w("algorithm KrylovNewton")
    elif _alg in ("newton",):
        w("algorithm Newton")
    else:
        # NewtonLineSearch is reliable for softening
        w(f"algorithm NewtonLineSearch {line_search_eta:.3g}")
    w("")
    w("# 2) Displacement Control parameters")
    w("# ============================================================")
    w("# dU = displacement increment per step (NEGATIVE = downward)")
    w("# Smaller steps = more stable but slower")
    w("# Typical: -0.05 to -0.2 mm per step")
    w("# ============================================================")
    w("set dU [expr {-1.0 * abs($dU_init)}]  ;# Ensure negative (downward)")
    w("set dU_min -0.001  ;# Minimum step size")
    w("set dU_max [expr {-1.0 * abs($dU_init)}]  ;# Maximum = initial")
    w("integrator DisplacementControl $controlNode $controlDOF $dU")
    w("analysis Static")
    w("")
    w("set current_step 0")
    w(f"set max_steps {max(3000, int(float(max_steps)))}")  # More steps for full curve
    w("set P_current 0.0  ;# Track current load for post-processing")
    # Prevent duplicate rows if the analysis fails to advance the pseudo-time (lambda)
    w("set lam_prev -1.0e99")
    w("set RL 0.0")
    w("set RM 0.0")
    w("set RR 0.0")
    # --- Stop criteria based on post-peak load drop (80% of Pmax) ---
    w("set Ppeak_abs 0.0")
    w("set postPeak 0")
    w("set peakDropCount 0")
    w("set below80Count 0")
    w("set peak_detect_ratio 0.98")    ;# peak detected when |P| < 0.98*Pmax for N steps
    w("set peak_detect_steps 5")       ;# need 5 consecutive steps to confirm peak
    w("set stop_drop_ratio 0.60")      ;# stop when |P| < 0.60*Pmax after peak (60% for full curve)
    w("set stop_confirm_steps 3")
    w("set target_disp_abs [expr abs($targetDisp)]")
    
    # --- Oscillation detection (prevents infinite snap-back loops) ---
    w("set lam_prev2 0.0")           ;# lambda from 2 steps ago
    w("set oscillation_count 0")     ;# count of direction reversals
    w("set max_oscillations 5")      ;# stop after this many (snap-back detected)
    w("set lam_direction 0")         ;# 1=increasing, -1=decreasing, 0=unknown
    w("set snap_back_detected 0")    ;# flag for parametric study filtering
    # --- Smart indicators for parametric studies ---
    w("set delta_at_06Pmax 0.0")     ;# displacement at 60% of Pmax (ascending)
    w("set delta_at_08Pmax_desc 0.0");# displacement at 80% of Pmax (descending)
    w("set delta_at_Pmax 0.0")       ;# displacement at peak load
    w("set passed_06Pmax 0")
    w("set softening_started 0")
    # Fix any orphan (unconnected) nodes: they create zero-stiffness DOFs and can make the matrix singular.
    w('proc __fixOrphanNodes {} {')
    w('    set allNodes [getNodeTags]')
    w('    array set used {}')
    w('    foreach e [getEleTags] {')
    w('        foreach n [eleNodes $e] { set used($n) 1 }')
    w('    }')
    w('    foreach n $allNodes {')
    w('        if {![info exists used($n)]} {')
    w('            fix $n 1 1 1 1 1 1')
    w('        }')
    w('    }')
    w('}')
    w('__fixOrphanNodes')
    w('')
    w('puts ">> STARTING DISPLACEMENT CONTROL ANALYSIS..."')
    w('puts "   Control Node: $controlNode, DOF: $controlDOF"')
    w('puts "   Initial dU: $dU mm/step"')
    w('puts "   Target Displacement: $targetDisp mm"')

    # ---- Robust convergence helper (auto-retry strategies) ----
    # Enhanced for post-peak convergence with ForceBeamColumn elements
    w('proc __tryAnalyzeOneStep {} {')
    w('    global controlNode controlDOF dU dU_min postPeak')
    w('    # Tries to advance the solution by one step; if it fails, tries fallback strategies.')
    w('    set ok [analyze 1]')
    w('    if {$ok == 0} {return 0}')
    w('    puts "   !! Convergence difficulty. Trying fallback strategies..."')
    w('    ')
    w('    # Strategy 1: Relaxed tolerance + Newton')
    w('    test NormDispIncr 1.0e-4 300 0')
    w('    algorithm Newton')
    w('    set ok [analyze 1]')
    w('    if {$ok == 0} {return 0}')
    w('    ')
    w('    # Strategy 2: Energy-based test (better for softening)')
    w('    test EnergyIncr 1.0e-4 400 0')
    w('    algorithm Newton')
    w('    set ok [analyze 1]')
    w('    if {$ok == 0} {return 0}')
    w('    ')
    w('    # Strategy 3: NewtonLineSearch with relaxed tolerance')
    w('    test NormDispIncr 1.0e-3 400 0')
    w('    algorithm NewtonLineSearch 0.8')
    w('    set ok [analyze 1]')
    w('    if {$ok == 0} {return 0}')
    w('    ')
    w('    # Strategy 4: KrylovNewton (strongest for softening)')
    w('    test EnergyIncr 1.0e-3 500 0')
    w('    algorithm KrylovNewton')
    w('    set ok [analyze 1]')
    w('    if {$ok == 0} {return 0}')
    w('    ')
    w('    # Strategy 5: Very relaxed tolerance (for severe nonlinearity)')
    w('    test NormDispIncr 1.0e-2 600 0')
    w('    algorithm Newton')
    w('    set ok [analyze 1]')
    w('    if {$ok == 0} {return 0}')
    w('    ')
    w('    # Strategy 6: BFGS with high tolerance')
    w('    test NormDispIncr 1.0e-2 600 0')
    w('    algorithm BFGS')
    w('    set ok [analyze 1]')
    w('    if {$ok == 0} {return 0}')
    w('    ')
    w('    # Strategy 7: Broyden (alternative quasi-Newton)')
    w('    test NormDispIncr 1.0e-2 600 0')
    w('    algorithm Broyden 8')
    w('    set ok [analyze 1]')
    w('    if {$ok == 0} {return 0}')
    w('    ')
    w('    # Last-resort: Very small displacement step with high tolerance')
    w('    puts "      > Last-resort: Smaller displacement step dU = -0.01"')
    w('    integrator DisplacementControl $controlNode $controlDOF -0.01')
    w('    algorithm KrylovNewton')
    w('    test NormDispIncr 1.0e-2 800 0')
    w('    set ok [analyze 1]')
    w('    # Restore original dU')
    w('    integrator DisplacementControl $controlNode $controlDOF $dU')
    w('    return $ok')
    w('}')
    w('')

    if load_span.lower().startswith('b'):
        w('puts "   Reference Load = [expr $P_ref * 2] N (2 × $P_ref N per point)"')
    else:
        w('puts "   Reference Load = $P_ref N"')
    w('puts "   Target Displacement = $target_disp_abs mm"')
    w('puts "   Stop Criterion: 60% of Pmax after peak (full softening curve)"')
    w("")
    w("while {$current_step < $max_steps} {")
    w("  # A) Perform one Displacement Control step")
    w('  puts ">>> Step $current_step: dU=$dU mm, postPeak=$postPeak"')
    w("  set ok [__tryAnalyzeOneStep]")
    w("  if {$ok != 0} {")
    w('    puts "   ! Convergence difficulty at step $current_step. Reducing step size..."')
    w('    catch {puts "      residual(testNorm)=[testNorm]"}')
    w("    set tries 0")
    w("    while {$ok != 0 && $tries < 30} {")
    w("      set dU [expr $dU * 0.5]")
    w('      puts "   > Cut-back try=$tries: dU=$dU"')
    w("      if {abs($dU) < abs($dU_min)} {")
    w('        puts "   !!! Step size too small. Stopping."')
    w("        break")
    w("      }")
    w("      integrator DisplacementControl $controlNode $controlDOF $dU")
    w("      set ok [__tryAnalyzeOneStep]")
    w("      incr tries")
    w("    }")
    w("    if {$ok != 0} {")
    w('      puts "   !!! Analysis Failed after all recovery attempts."')
    w("      break")
    w("    } else {")
    w('      puts "   > Recovered after cut-back. Continuing..."')
    w("    }")
    w("  }")
    w("")
    
    # ============================================================
    # STEP SIZE RECOVERY for Displacement Control
    # ============================================================
    w("  # Step size recovery: gradually restore dU after successful step")
    w("  if {$ok == 0 && abs($dU) < abs($dU_max)} {")
    w("    if {$postPeak == 0} {")
    w("      # Pre-peak: normal recovery")
    w("      set dU_new [expr {$dU * 1.5}]")
    w("    } else {")
    w("      # Post-peak: slower recovery to maintain stability")
    w("      set dU_new [expr {$dU * 1.2}]")
    w("      # Also limit max step in post-peak")
    w("      set dU_post_max [expr {$dU_max * 0.5}]")
    w("      if {abs($dU_new) > abs($dU_post_max)} {set dU_new $dU_post_max}")
    w("    }")
    w("    if {abs($dU_new) > abs($dU_max)} {set dU_new $dU_max}")
    w("    set dU $dU_new")
    w("    integrator DisplacementControl $controlNode $controlDOF $dU")
    w("  }")
    w("")
    
    w("  # B) Record results")
    w("  reactions")
    w("  ")
    w("  # For Displacement Control: lambda is just step counter, not load factor")
    w("  # The actual load is calculated from reactions")
    w("  set lam $current_step")
    w(f"  set dL [nodeDisp {nLoadL} 2]")
    w(f"  set dR [nodeDisp {nLoadR} 2]")
    # Use a consistent deflection measure for curve_disp:
    if load_span.lower().startswith('b'):
        w(f"  set dC_L [nodeDisp {nLoadL} 2]")
        w(f"  set dC_R [nodeDisp {nLoadR} 2]")
        w("  set dC [expr (abs($dC_L) > abs($dC_R)) ? $dC_L : $dC_R]")
    else:
        w("  set dC [nodeDisp $controlNode 2]")
    w("  set dC_mm [expr {$dC}]")
    w("  # reactions at supports (vertical Y = DOF 2)")
    w(f"  set RL [nodeReaction {nLS} 2]")
    w(f"  set RM [nodeReaction {nMS} 2]")
    w(f"  set RR [nodeReaction {nRS} 2]")
    w("  ")
    w("  # Calculate total load from reactions (more accurate for DC)")
    w("  # For a simply supported beam with point load, P = -(RL + RM + RR)")
    w("  set Ptot [expr {-1.0 * ($RL + $RM + $RR)}]  ;# Total vertical reaction = applied load")
    w('  puts $fhDispL "$lam $dL"')
    w('  puts $fhDispR "$lam $dR"')
    w('  puts $fhCurveDisp "$lam $dC_mm"')
    w(f"  set uLoadLx [nodeDisp {nLoadL} 1]")
    w(f"  set uLoadRx [nodeDisp {nLoadR} 1]")
    w(f"  set uLoadLz [nodeDisp {nLoadL} 3]")
    w(f"  set uLoadRz [nodeDisp {nLoadR} 3]")
    w('  puts $fhCurveLoad "$lam $RL $RM $RR $uLoadLx $uLoadRx $uLoadLz $uLoadRz"')
    w('  # Flush output buffers')
    w('  flush $fhDispL')
    w('  flush $fhDispR')
    w('  flush $fhCurveDisp')
    w('  flush $fhCurveLoad')
    w('  puts "Step $current_step: disp=$dC_mm mm, P=$Ptot N, postPeak=$postPeak"')
    w('')
    
    # --- Track smart indicators for parametric studies ---
    w('  set Pabs [expr abs($Ptot)]')
    w('  set dC_abs [expr abs($dC_mm)]')
    w('  # Track delta at 60% Pmax (ascending) for ductility calculation')
    w('  if {$passed_06Pmax == 0 && $Ppeak_abs > 0 && $Pabs >= 0.6*$Ppeak_abs} {')
    w('    set delta_at_06Pmax $dC_abs')
    w('    set passed_06Pmax 1')
    w('  }')
    w('')
    
    # Peak detection and stop criteria
    w('  # C) Peak detection and stop criteria')
    w('  if {$Pabs > $Ppeak_abs} {')
    w('    set Ppeak_abs $Pabs')
    w('    set delta_at_Pmax $dC_abs')
    w('    set peakDropCount 0')
    w('    set below80Count 0')
    w('    set postPeak 0')
    w('  } else {')
    w('    if {!$postPeak} {')
    w('      if {$Ppeak_abs > 0.0 && $Pabs < $peak_detect_ratio*$Ppeak_abs} {')
    w('        incr peakDropCount')
    w('        if {$peakDropCount >= $peak_detect_steps} {')
    w('          set postPeak 1')
    w('          set below80Count 0')
    w('          puts ">> Peak detected! Pmax=$Ppeak_abs N, delta_at_Pmax=$delta_at_Pmax mm"')
    w('          puts "   Entering softening branch..."')
    w('        }')
    w('      } else {')
    w('        set peakDropCount 0')
    w('      }')
    w('    }')
    w('  }')
    w('')
    w('  # Track delta at 80% Pmax (descending) for ductility')
    w('  if {$postPeak && $delta_at_08Pmax_desc == 0 && $Pabs <= 0.8*$Ppeak_abs} {')
    w('    set delta_at_08Pmax_desc $dC_abs')
    w('    puts ">> 80% Pmax reached (descending): delta_80=$delta_at_08Pmax_desc mm"')
    w('  }')
    w('')
    w('  # D) Stop rule: after peak, stop when |P| drops to stop_drop_ratio of Pmax')
    w('  if {$postPeak} {')
    w('    if {$Pabs <= $stop_drop_ratio*$Ppeak_abs} {')
    w('      incr below80Count')
    w('      # Record displacement at 80% Pmax (descending) for ductility')
    w('      if {$delta_at_08Pmax_desc == 0.0} {')
    w('        set delta_at_08Pmax_desc $dC_abs')
    w('      }')
    w('      if {$below80Count >= $stop_confirm_steps} {')
    w('        puts ""')
    w('        puts "========================================================"')
    w('        puts "SUCCESS: Reached target load drop (post-peak softening complete)"')
    w('        puts "========================================================"')
    w('        puts [format "  Peak Load (Pmax) = %.2f kN" [expr $Ppeak_abs/1000.0]]')
    w('        puts [format "  Current Load     = %.2f kN (%.0f%% of Pmax)" [expr $Pabs/1000.0] [expr $Pabs/$Ppeak_abs*100]]')
    w('        puts [format "  Displacement     = %.2f mm" $dC_abs]')
    w('        puts "========================================================"')
    w('        break')
    w('      }')
    w('    } else {')
    w('      set below80Count 0')
    w('    }')
    w('  }')
    w("")
    w("  # E) Stopping criterion (target displacement)")
    if load_span.lower().startswith('b'):
        w("  if {abs($dC_mm) >= $target_disp_abs} {")
    else:
        w("  set current_disp [nodeDisp $controlNode $controlDOF]")
        w("  if {abs($current_disp) >= $target_disp_abs} {")
    w('    puts ">> Target displacement reached: $target_disp_abs mm"')
    w("    break")
    w("  }")
    w("")
    w("  incr current_step")
    w("}")
    w("")
    w("")
    w("close $fhDispL")
    w("close $fhDispR")
    w("close $fhCurveDisp")
    w("close $fhCurveLoad")
    w("")
    w("# ---- Calculate Ductility Indicators ----")
    w("set ductility_proxy 0.0")
    w("if {$delta_at_06Pmax > 0.01 && $delta_at_08Pmax_desc > 0.01} {")
    w("  set ductility_proxy [expr $delta_at_08Pmax_desc / $delta_at_06Pmax]")
    w("}")
    w("")
    w("# ---- Final Results Summary ----")
    w('puts ""')
    w('puts "============================================"')
    w('puts "ANALYSIS SUMMARY (Displacement Control)"')
    w('puts "============================================"')
    w('puts ""')
    w('puts "--- CAPACITY ---"')
    w('puts [format "  Pmax (Peak Load)     = %.2f kN" [expr $Ppeak_abs/1000.0]]')
    w('puts [format "  Delta @ Pmax         = %.3f mm" $delta_at_Pmax]')
    w('puts ""')
    w('puts "--- DUCTILITY INDICATORS ---"')
    w('puts [format "  Delta @ 0.6Pmax (asc)  = %.3f mm" $delta_at_06Pmax]')
    w('puts [format "  Delta @ 0.8Pmax (desc) = %.3f mm" $delta_at_08Pmax_desc]')
    w('puts [format "  Ductility Proxy (mu)   = %.2f" $ductility_proxy]')
    w('puts ""')
    w('puts "--- BEHAVIOR FLAGS ---"')
    w('if {$snap_back_detected == 1} {')
    w('  puts "  Snap-Back           = YES (brittle failure)"')
    w('} else {')
    w('  puts "  Snap-Back           = NO (ductile softening)"')
    w('}')
    w('puts [format "  Oscillation Count    = %d" $oscillation_count]')
    w('puts [format "  Total Steps          = %d" $current_step]')
    w('puts "============================================"')
    w("")
    w("# ---- Write indicators to file for batch processing ----")
    w('set fhInd [open "indicators.out" "w"]')
    w('puts $fhInd "# Smart Indicators for Parametric Study"')
    w('puts $fhInd "Pmax_kN=[expr $Ppeak_abs/1000.0]"')
    w('puts $fhInd "delta_at_Pmax_mm=$delta_at_Pmax"')
    w('puts $fhInd "delta_at_06Pmax_mm=$delta_at_06Pmax"')
    w('puts $fhInd "delta_at_08Pmax_desc_mm=$delta_at_08Pmax_desc"')
    w('puts $fhInd "ductility_proxy=$ductility_proxy"')
    w('puts $fhInd "snap_back=$snap_back_detected"')
    w('puts $fhInd "oscillation_count=$oscillation_count"')
    w('puts $fhInd "total_steps=$current_step"')
    w('close $fhInd')
    w("")
    w("# ---- Final Equilibrium Check ----")
    w("# NOTE: After snap-back failure, equilibrium at final step may be poor")
    w("#       because the structure has collapsed. Peak load is the key result.")
    w("# P_applied is negative (downward), reactions are positive (upward)")
    w("# Equilibrium: R_L + R_M + R_R + P_applied = 0")
    w("# Or: R_L + R_M + R_R = -P_applied = |P_applied|")
    # For "Both" loading, load is applied at TWO points, so total = 2 * P_ref * lambda
    if load_span.lower().startswith('b'):
        w("set P_applied [expr $lam * $P_ref * 2.0]  ;# Both spans loaded")
    else:
        w("set P_applied [expr $lam * $P_ref]  ;# Single span loaded")
    w("set R_signed [expr $RL + $RM + $RR]")
    w("set R_magnitude [expr abs($RL) + abs($RM) + abs($RR)]")
    w("set P_magnitude [expr abs($P_applied)]")
    w("")
    w("# Signed equilibrium error (detects sign issues)")
    w("set equil_err_signed [expr abs($R_signed - $P_magnitude) / max($P_magnitude, 1.0) * 100.0]")
    w("# Magnitude equilibrium error")
    w("set equil_err_mag [expr abs($R_magnitude - $P_magnitude) / max($P_magnitude, 1.0) * 100.0]")
    w("")
    w('puts ""')
    w('puts "============================================"')
    w('puts "EQUILIBRIUM CHECK (Final Step):"')
    w('puts "============================================"')
    w('puts [format "  Applied Load P     = %.2f N (%.2f kN)" $P_applied [expr abs($P_applied)/1000.0]]')
    w('puts [format "  Reactions (signed) = %.2f N" $R_signed]')
    w('puts [format "    R_L = %.2f N" $RL]')
    w('puts [format "    R_M = %.2f N" $RM]')
    w('puts [format "    R_R = %.2f N" $RR]')
    w('puts ""')
    w('puts [format "  Equilibrium Error (signed)    = %.3f %%" $equil_err_signed]')
    w('puts [format "  Equilibrium Error (magnitude) = %.3f %%" $equil_err_mag]')
    w("")
    w("if {$snap_back_detected == 1 && $equil_err_signed > 50.0} {")
    w('    puts "  STATUS: SNAP-BACK - Large error expected after structural collapse"')
    w('    puts "          The PEAK LOAD reported above is the structural capacity."')
    w("} elseif {$equil_err_signed > 5.0} {")
    w('    puts "  STATUS: WARNING - Equilibrium error > 5%"')
    w("} elseif {$equil_err_signed > 1.0} {")
    w('    puts "  STATUS: CAUTION - Equilibrium error > 1%"')
    w("} else {")
    w('    puts "  STATUS: OK - Equilibrium satisfied"')
    w("}")
    w("")
    w("# Check for uplift (negative reaction)")
    w("if {$RL < 0 || $RR < 0} {")
    w('    puts "  NOTE: Uplift detected at outer support(s)"')
    w("}")
    w('puts "============================================"')
    w('puts ""')
    w('puts "Analysis completed"')
    w("")
    # ---- Write RC section zoning map (for verification) ----
    try:
        map_path = tcl_path.parent / "rc_section_map.out"
        with open(map_path, "w", encoding="utf-8") as fh:
            fh.write("# RC section map (3D)\n")
            fh.write("# eleTag, xa, xb, xc, integ (1=hogging,2=sagging)\n")
            for info in rc_element_info:
                fh.write(
                    f"{int(info.get('ele_tag'))} "
                    f"{float(info.get('xa')):.6g} {float(info.get('xb')):.6g} {float(info.get('xc')):.6g} "
                    f"{1 if bool(info.get('is_hogging')) else 2}\n"
                )
    except Exception:
        pass


    # Write file
    tcl_path.write_text("\n".join(out_lines), encoding="utf-8")

    return {
        "node_ids": node_ids,
        "x": {"xJL": xJL, "xJR": xJR, "xM": xM, "xLoadL": xLoadL, "xLoadR": xLoadR, "xP0": xP0, "xP1": xP1},
        "joint": {"nMS": nMS, "nJL": nJL, "nJR": nJR},
        "monitor": {
            "P0R": {"x": float(xM),     "ele": int(mon_ele_P0R) if mon_ele_P0R else None, "end": "i"},
            "P1R": {"x": float(xP1),    "ele": int(mon_ele_P1R) if mon_ele_P1R else None, "end": "i"},
            "SR":  {"x": float(xLoadR), "ele": int(mon_ele_SR)  if mon_ele_SR  else None, "end": "i"},
        },
        "mode": "3D",
        "auto_design": design_audit,
    }
