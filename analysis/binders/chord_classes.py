"""Chord diagram binder_class x MHC class (interface connectivity).

The connection matrix is computed from the canonical population
(interface_analysis_curated: "full" interface, dG in [-200, 0], 1 row per
pdb_id, with a binder_class) plus the supplement without Rosetta metrics and
MANUAL_CONNECTIONS.

Output: results/chord_classes/chord_diagram.{pdf,png}"""
import pandas as pd

from analysis.common import paths
from analysis.common.classes import fix_tcr_greek_letters

OUT = paths.RESULTS / "chord_classes"

BINDER_SHORT = {"TCRα|TCRβ": "TCRα|β", "TCRβ|TCRδ": "TCRβ|δ", "TCRδ|TCRγ": "TCRδ|γ"}
MHC_SHORT = {"HLA Class Ia": "HLA Ia", "HLA Class Ib": "HLA Ib"}


def computed_connection_data():
    def norm(x):
        return fix_tcr_greek_letters("|".join(sorted(str(x).split("|")))) if pd.notna(x) else x
    df = pd.read_csv(paths.BINDER_DATA / "interface_analysis_curated.csv")
    df["pdb_id"] = df["pdb_id"].str.lower()
    df["binder_class"] = df["binder_class"].apply(norm)
    df = df[df["dG_total"].between(-200, 0) & (df["interface_type"] == "full")].drop_duplicates("pdb_id")
    supp = pd.read_csv(paths.BINDER_DATA / "rosetta_missing_supplement.csv")
    supp["binder_class"] = supp["binder_class"].apply(norm)
    d = pd.concat([df, supp], ignore_index=True).dropna(subset=["binder_class", "mhc_class"])
    conn = {}
    for (b, m), n in d.groupby(["binder_class", "mhc_class"]).size().items():
        conn.setdefault(BINDER_SHORT.get(b, b), {})[MHC_SHORT.get(m, m)] = int(n)
    return conn


# Connections added by hand. UL18 x LIR-1 (LILRB1), PDB 3D2U: LIR-1 only touches the
# a3 domain + b2m of UL18 (no contact residue on the a1-a2 platform, >=2 atoms within
# 5 A), so it is not in the interface table, which only covers the platform. It is
# used in this diagram only.
MANUAL_CONNECTIONS = {
    "LIR-1": {"UL18": 1},   # 3d2u
}


def connection_data():
    computed = computed_connection_data()
    for _b, _conn in MANUAL_CONNECTIONS.items():
        for _m, _n in _conn.items():
            computed.setdefault(_b, {})[_m] = computed.get(_b, {}).get(_m, 0) + _n
            print(f"[chord] manual connection: {_b} x {_m} (+{_n})")
    return computed


def chord_binder_mhc():
    global ARC_W, AnnotationBbox, BINDER_COLORS, BINDER_FALLBACK, BINDER_LABEL_OVERRIDE, BINDER_N, BINDER_ORDER, BND_SEG_GAP
    global BRACK_LW, BRACK_R1, BRACK_R2, CHORD_ALPHA, COLOR_CLASS, COLOR_FALLBACK, CONNECTION_DATA
    global CURVED_LABELS, GRP_LABEL_LINE_DR, BRACK_TICK_LEN, GROUP_GAP_DEG, CURVED_TEXT_TRACKING, FAMILY_TINT, FIG_H, FIG_W, FONT_BND_LG, FONT_BND_MD, FONT_BND_SM
    global FONT_GRP_LBL, FONT_MHC_LBL, FONT_SUPER_LBL, FONT_TARGETS_LBL, FontProperties, GAP_DEG, GRP_LABEL_R_GAP, IMAGE_R
    global LBL_R, MHC_BRACK_COLOR, MHC_BRACK_LABEL, MHC_BRACK_LBL_R, MHC_BRACK_R1, MHC_CLASS_ORDER, MHC_FRAC, MHC_LABEL_R_GAP
    global MHC_N, MHC_PRESENT, MHC_SEG_GAP, MHC_SUPER_GROUPS, MHC_SUPER_R, MHC_TARGETS_R, MIN_BINDER_FRAC, MIN_MHC_FRAC
    global OUT_DIR, OffsetImage, PHYLO_GROUPS, R, SUPER_BAND_W, TARGETS_LW, TICK_LW, _
    global _RENDERER, _adj_f, _adj_mhc_f, _arc_pts, _b, _bconn, _cubic_bezier, _cur
    global _eff_bnd_deg, _eff_mhc_deg, _hex2rgb, _mhc, _n, _norm_f, _norm_mhc_f, _rot_ha
    global _span, _sum_adj, _sum_mhc_f, _tot_bnd, a_e, a_s, ax, b
    global be, binder_chord_seg, binder_family, binder_seg, binder_start, bold, bs, center_deg
    global chord_list, col, color, colorsys, seg_color, cur, draw_arc_band, draw_chord
    global draw_curved_text, draw_mhc_super_bracket, draw_mhc_targets, draw_phylo_bracket, ext, fig, fontsize, fs
    global ginfo, gname, ha, lbl, leg_handles, lighten, matplotlib, me
    global mhc, mhc_chord_seg, mhc_col, mhc_end, mhc_seg, mhc_start, mid, mpatches
    global ms, n, name, np, os, plt, radial_text, radius
    global s, text, tot, total_binder_deg, total_mhc_deg, total_mhc_n, warnings, zorder
    """Chord diagram: binder class × MHC class interface connectivity."""

    import os, warnings, colorsys
    import numpy as np
    import matplotlib, matplotlib.pyplot as plt, matplotlib.patches as mpatches
    from matplotlib.offsetbox import OffsetImage, AnnotationBbox
    from matplotlib.font_manager import FontProperties

    matplotlib.rcParams.update({"font.family":"sans-serif","font.size":9,
                                 "pdf.fonttype":42,"ps.fonttype":42})

    # ═════════════════════════════════════════════════════════════════════════════
    #  ①  USER-EDITABLE CONFIGURATION
    # ═════════════════════════════════════════════════════════════════════════════

    # ── Geometry ──────────────────────────────────────────────────────────────────
    R               = 1.0
    ARC_W           = 0.060
    GAP_DEG         = 6.0
    MHC_FRAC        = 0.30    # fraction of circle for MHC arc
    MIN_BINDER_FRAC = 0.022   # minimum angular fraction per binder_class
    MIN_MHC_FRAC    = 0.060   # minimum angular fraction per MHC class (prevents label overlap)
    CHORD_ALPHA     = 0.50
    MHC_SEG_GAP     = 0.80
    BND_SEG_GAP     = 0.6
    GROUP_GAP_DEG   = 3.0     # extra gap between binder groups (TCR / NK / Antibody ...)

    # ── Font sizes (edit freely) ──────────────────────────────────────────────────
    FONT_MHC_LBL = 18.0   # MHC segment labels
    FONT_BND_LG  = 16.0   # Binder labels  (n ≥ 8)
    FONT_BND_MD  = 16.0   # Binder labels  (n = 2–7)
    FONT_BND_SM  = 16.0   # Binder labels  (n = 1)
    FONT_GRP_LBL = 18.0   # Phylo group names (TCR, NK receptor …)
    FONT_SUPER_LBL = 18.0  # (new) font size for MHC superclass labels (reserved)
    FONT_TARGETS_LBL = 18.0  # (new) font size for "MHC Homologs" label

    # ── Binder bracket geometry ───────────────────────────────────────────────────
    LBL_R    = R + ARC_W + 0.030   # individual binder-class label radius
    BRACK_R1 = R + ARC_W + 0.62    # inner bracket arc (past labels)
    BRACK_R2 = R + ARC_W + 0.70    # end of radial leader
    IMAGE_R  = R + ARC_W + 0.70    # group-name radius
    BRACK_LW = 0.9
    BRACK_TICK_LEN = 0.06   # length of the radial ends of the brackets
    TICK_LW  = 0.55

    # ── Curved titles ────────────────────────────────────────────────────────────
    GRP_LABEL_R_GAP      = 0.07   # radial gap between the bracket arc and the curved title
    GRP_LABEL_LINE_DR    = 0.10   # radial distance between the lines of a title with "\n"
    MHC_LABEL_R_GAP      = 0.05    # radial gap between the "MHC Homologs" arc and its curved title
    CURVED_TEXT_TRACKING = 1.0     # letter-spacing multiplier (1.0 = actual font width)

    # ── MHC "MHC Homologs" bracket geometry (replaced by new superclass brackets) ─────
    MHC_BRACK_R1    = R + ARC_W + 0.35   # (kept for compatibility, not used)
    MHC_BRACK_LBL_R = R + ARC_W + 0.44   # (kept for compatibility)
    MHC_BRACK_COLOR = "#FFD700"          # vibrant burnt-orange
    MHC_BRACK_LABEL = "MHC Homologs"          # (kept for compatibility)

    # ── New MHC superclass bracket geometry ──────────────────────────────────────
    MHC_SUPER_R    = R + ARC_W + 0.40    # radius for superclass brackets
    MHC_TARGETS_R  = R + ARC_W + 0.50    # radius for the outer "MHC Homologs" arc
    SUPER_BAND_W   = 0.04                # thickness of superclass bracket bands
    TARGETS_LW     = 1.5                 # line width of the "MHC Homologs" arc

    # ── Output ────────────────────────────────────────────────────────────────────
    OUT_DIR  = str(OUT)
    FIG_W, FIG_H = 16, 16

    # ── Colour palette ────────────────────────────────────────────────────────────
    COLOR_CLASS = {
        "HLA Ia":    "#2878C8",
        "HLA Ib":    "#6BAEE0",
        "HLA Ia SC": "#AAD0F0",
        "CD1":             "#C84820",
        "CD1 SC":          "#E07860",
        "OMCP":            "#F0A890",
        "EPCR":            "#158060",
        "MR1":             "#60C0A0",
        "MR1 SC":          "#30A080",
        "ZAG":             "#A06010",
        "FcRn":            "#808078",
        "MIC":             "#6058C8",
        "ULBP":            "#9090D8",
        "HFE":             "#C04070",
        "CPXV018":         "#A0A098",
        "UL18":            "#508010",
        "2L":              "#383836",
    }
    COLOR_FALLBACK = "#AAAAAA"

    FAMILY_TINT = {
        "TCR":         "#2E7D32",
        "NK receptor": "#1565C0",
        "Antibody and\nderivatives": "#D84315",
        "Viral":       "#6A1B9A",
        "Synthetic":   "#00838F",
        "Other":       "#AD1457",
    }

    # ── Binder colors (individual) ──────────────────────────────────────────────
    BINDER_COLORS = {
        "TCRα|β": "#2E7D32",
        "TCRδ|γ": "#81C784",
        "TCRβ|δ": "#4CAF50",
        "KIR3": "#1E88E5",
        "NKG2D": "#42A5F5",
        "KIR2": "#1565C0",
        "CD94|NKG2A": "#90CAF9",
        "LIR-1": "#0D47A1",
        "AbH|AbL": "#D84315",
        "scFv": "#FF7043",
        "E3": "#4A148C",
        "Echo 11": "#8E24AA",
        "Echo 18": "#AB47BC",
        "Echo 30": "#CE93D8",
        "Echo 6": "#6A1B9A",
        "UL16": "#7E57C2",
        "ALB": "#AD1457",
        "TAPBP": "#8D6E63",
        "CIDRα": "#D81B60",
        "TFR": "#F48FB1",
        "TNF": "#5D4037",
        "Synthetic PfEMP1": "#C2185B",
        "PfEMP1": "#880E4F",
        "TRACeR-I": "#616161",
        "DARPin": "#00897B",
        "miBd": "#0EE8D2",

        # Viral binders, in the purple family:
        # - VP90 (9oc7, 9wyd, 9nav, 9dbt): Human Astrovirus capsid spike, a viral
        #   ligand of FcRn (the receptor also bound by the echoviruses).
        # - US2 (1im3): human cytomegalovirus glycoprotein that targets HLA class I
        #   for degradation.
        # Keep in sync with BINDER_COLORS in binders/chimerax/binder_photos.py.
        "VP90": "#7B1FA2",
        "US2": "#512DA8",
        # Antibody formats, in the orange family (AbH|AbL, scFv):
        # - VHH (6v7z, 9hkq): nanobody (VHH domain of a camelid heavy-chain antibody).
        # - VHH|TCRa (6v80): the VHH nanobody co-crystallized with a full TCRαβ.
        "VHH": "#BF360C",
        "TCRα|VHH": "#FF5722",
        # - F7 (9tjx): Gla domain of coagulation factor VII bound to EPCR, the
        #   receptor also bound by CIDRα/PfEMP1; pink/brown family of "Other".
        "F7": "#EC407A",
        # - ALB|AbH (4n0u): ternary complex of FcRn, serum albumin and an engineered
        #   antibody Fc; the color blends the two families.
        "ALB|AbH": "#C2394D",
    }
    BINDER_FALLBACK = "#888888"

    # ── MHC superclass definitions ───────────────────────────────────────────────
    MHC_SUPER_GROUPS = {
        "Classical MHC-I": {
            "members": ["HLA Ia"],
            "fill": "#edcfc0",
            "edge": "#b85c2e"
        },
        "MHC mimetics": {
            "members": ["2L", "OMCP", "UL18"],
            "fill": "#c7edc0",
            "edge": "#45b82e"
        },
        "MHC-I like": {
            "members": ["CD1", "CD1 SC", "EPCR", "FcRn", "HFE", "MIC", "MR1", "ULBP", "ZAG"],
            "fill": "#c0deed",
            "edge": "#2e8ab8"
        },
        "Non-classical MHC-I": {
            "members": ["HLA Ib"],
            "fill": "#e5c0ed",
            "edge": "#a12eb8"
        }
    }

    # ── Connection matrix ─────────────────────────────────────────────────────────
    CONNECTION_DATA = connection_data()

    BINDER_LABEL_OVERRIDE = {"Synthetic PfEMP1": "S.PfEMP1"}

    BINDER_ORDER = [
        "TCRα|β", "TCRβ|δ", "TCRδ|γ",
        "KIR2", "KIR3", "NKG2D", "CD94|NKG2A", "LIR-1",
        "AbH|AbL", "ALB|AbH", "scFv", "VHH", "TCRα|VHH",
        "E3", "Echo 11", "Echo 18", "Echo 30", "Echo 6", "UL16", "VP90", "US2",
        "Synthetic PfEMP1", "TRACeR-I", "DARPin", "miBd",
        "ALB", "TAPBP", "TNF", "PfEMP1", "F7",
    ]

    MHC_CLASS_ORDER = [
        "HLA Ia", "HLA Ib", "MR1",
        "CD1", "CD1 SC",
        "EPCR", "FcRn",
        "MIC", "ULBP",
        "HFE", "ZAG",
        "OMCP", "2L", "UL18",
    ]

    # Binder groups, by biological family of the binder. "Synthetic" gathers the
    # computationally designed / de novo binders:
    #   - Synthetic PfEMP1: synthetic mimic of an EPCR-binding PfEMP1
    #   - TRACeR-I (9dl1): engineered T cell receptor mimic
    #   - DARPin (9fe1): Designed Ankyrin Repeat Protein
    #   - miBd (9nnf/9min/9o5s): de novo designed (mini)binder
    # "Other" gathers natural proteins: ALB = human serum albumin; TAPBP = tapasin;
    # TNF = human TNF-alpha; PfEMP1 = natural Plasmodium falciparum variant; F7 =
    # natural Gla domain of coagulation factor VII.
    PHYLO_GROUPS = {
        "TCR": {
            "members":     ["TCRα|β", "TCRβ|δ", "TCRδ|γ"],
            "image":       None,
            "label_color": "#2E7D32",
        },
        "NK receptor": {
            "members":     ["KIR3", "NKG2D", "KIR2", "CD94|NKG2A", "LIR-1"],
            "image":       None,
            "label_color": "#1565C0",
        },
        "Antibody and\nderivatives": {
            "members":     ["AbH|AbL", "ALB|AbH", "scFv", "VHH", "TCRα|VHH"],
            "image":       None,
            "label_color": "#D84315",
        },
        "Viral": {
            "members":     ["E3", "Echo 11", "Echo 18", "Echo 30", "Echo 6", "UL16", "VP90", "US2"],
            "image":       None,
            "label_color": "#6A1B9A",
        },
        "Synthetic": {
            "members":     ["Synthetic PfEMP1", "TRACeR-I", "DARPin", "miBd"],
            "image":       None,
            "label_color": "#00838F",
        },
        "Other": {
            "members":     ["ALB", "TAPBP", "TNF", "PfEMP1", "F7"],
            "image":       None,
            "label_color": "#AD1457",
        },
    }

    # Binder classes of the data that are not in BINDER_ORDER go to the end of the
    # "Other" group.
    for _b in CONNECTION_DATA:
        if _b not in BINDER_ORDER:
            print(f"[chord] binder_class '{_b}' not in BINDER_ORDER -> added to the 'Other' group")
            BINDER_ORDER.append(_b)
            PHYLO_GROUPS["Other"]["members"].append(_b)
    # Classes of BINDER_ORDER without connections are left out of the figure.
    for _b in [b for b in BINDER_ORDER if b not in CONNECTION_DATA]:
        print(f"[chord] binder_class '{_b}' has no connections -> left out of the figure")
        BINDER_ORDER.remove(_b)
        for _g in PHYLO_GROUPS.values():
            if _b in _g["members"]:
                _g["members"].remove(_b)

    # ═════════════════════════════════════════════════════════════════════════════
    #  ②  COLOUR UTILITIES
    # ═════════════════════════════════════════════════════════════════════════════
    def _hex2rgb(h):
        h = h.lstrip("#")
        return tuple(int(h[i:i+2],16)/255 for i in (0,2,4))

    def lighten(hex_color, factor=0.55):
        r,g,b = _hex2rgb(hex_color)
        h,s,v = colorsys.rgb_to_hsv(r,g,b)
        return colorsys.hsv_to_rgb(h, s*(1-factor), min(1.0, v+factor*0.35))

    def mhc_col(mhc):
        return COLOR_CLASS.get(mhc, COLOR_FALLBACK)

    # ═════════════════════════════════════════════════════════════════════════════
    #  ③  ANGLE ALLOCATION
    # ═════════════════════════════════════════════════════════════════════════════
    total_mhc_deg    = MHC_FRAC * 360.0
    total_binder_deg = (1.0 - MHC_FRAC) * 360.0 - 2*GAP_DEG

    mhc_start    = 145.0 - total_mhc_deg / 2.0
    mhc_end      = 145.0 + total_mhc_deg / 2.0
    binder_start = mhc_end + GAP_DEG

    MHC_N = {}
    for _bconn in CONNECTION_DATA.values():
        for _mhc, _n in _bconn.items():
            MHC_N[_mhc] = MHC_N.get(_mhc, 0) + _n
    MHC_PRESENT = [m for m in MHC_CLASS_ORDER if m in MHC_N]
    total_mhc_n = sum(MHC_N[m] for m in MHC_PRESENT)

    _eff_mhc_deg = total_mhc_deg - (len(MHC_PRESENT)-1)*MHC_SEG_GAP
    # apply minimum fraction per MHC class (prevents tiny classes from overlapping)
    _adj_mhc_f  = {m: max(MHC_N[m]/total_mhc_n, MIN_MHC_FRAC) for m in MHC_PRESENT}
    _sum_mhc_f  = sum(_adj_mhc_f.values())
    _norm_mhc_f = {m: f/_sum_mhc_f for m, f in _adj_mhc_f.items()}
    mhc_seg = {}
    _cur = mhc_start
    for mhc in MHC_PRESENT:
        _span = _norm_mhc_f[mhc] * _eff_mhc_deg
        mhc_seg[mhc] = (_cur, _cur+_span)
        _cur += _span + MHC_SEG_GAP

    BINDER_N = {b: sum(CONNECTION_DATA[b].values()) for b in BINDER_ORDER}
    _tot_bnd  = sum(BINDER_N.values())
    # Minimum arc per binder: classes below MIN_BINDER_FRAC get the minimum, and the
    # rest is shared proportionally among the others (repeated until stable).
    assert MIN_BINDER_FRAC * len(BINDER_ORDER) < 1, (
        f"MIN_BINDER_FRAC={MIN_BINDER_FRAC} x {len(BINDER_ORDER)} binders >= 1: lower the minimum")
    _fixed = set()
    while True:
        _free = [b for b in BINDER_ORDER if b not in _fixed]
        _rest = 1.0 - MIN_BINDER_FRAC * len(_fixed)
        _tot_free = sum(BINDER_N[b] for b in _free)
        _norm_f = {b: MIN_BINDER_FRAC for b in _fixed}
        _norm_f.update({b: _rest * BINDER_N[b] / _tot_free for b in _free})
        _new = {b for b in _free if _norm_f[b] < MIN_BINDER_FRAC}
        if not _new:
            break
        _fixed |= _new

    # extra gap between binder groups, so that neighboring brackets do not touch
    _fam = {b: g for g, info in PHYLO_GROUPS.items() for b in info["members"]}
    _n_fam_breaks = sum(1 for a, b in zip(BINDER_ORDER, BINDER_ORDER[1:]) if _fam.get(a) != _fam.get(b))
    _eff_bnd_deg = (total_binder_deg - (len(BINDER_ORDER)-1)*BND_SEG_GAP
                    - _n_fam_breaks*GROUP_GAP_DEG)
    binder_seg = {}
    _cur = binder_start
    for i, b in enumerate(BINDER_ORDER):
        if i and _fam.get(BINDER_ORDER[i-1]) != _fam.get(b):
            _cur += GROUP_GAP_DEG
        _span = _norm_f[b]*_eff_bnd_deg
        binder_seg[b] = (_cur, _cur+_span)
        _cur += _span + BND_SEG_GAP

    mhc_chord_seg    = {m:{} for m in MHC_PRESENT}
    binder_chord_seg = {b:{} for b in BINDER_ORDER}

    for mhc in MHC_PRESENT:
        ms,me = mhc_seg[mhc]; tot = sum(CONNECTION_DATA[b].get(mhc,0) for b in BINDER_ORDER); cur = ms
        for b in BINDER_ORDER:
            n = CONNECTION_DATA[b].get(mhc,0)
            if not n: continue
            s = (n/tot)*(me-ms); mhc_chord_seg[mhc][b] = (cur, cur+s); cur += s

    for b in BINDER_ORDER:
        bs,be = binder_seg[b]; cur = bs
        for mhc in MHC_PRESENT:
            n = CONNECTION_DATA[b].get(mhc,0)
            if not n: continue
            s = (n/BINDER_N[b])*(be-bs); binder_chord_seg[b][mhc] = (cur, cur+s); cur += s

    # ═════════════════════════════════════════════════════════════════════════════
    #  ④  DRAWING UTILITIES
    # ═════════════════════════════════════════════════════════════════════════════
    def _arc_pts(a_s, a_e, r, n=128):
        t = np.linspace(np.radians(a_s), np.radians(a_e), n)
        return np.column_stack([r*np.cos(t), r*np.sin(t)])

    def draw_arc_band(ax, a_s, a_e, r_in, r_out, fc, ec="none", lw=0.5, zorder=3):
        out   = _arc_pts(a_s, a_e, r_out, 128)
        inn   = _arc_pts(a_e, a_s, r_in,  128)
        verts = np.vstack([out, inn, out[:1]])
        ax.add_patch(plt.Polygon(verts, closed=True, facecolor=fc, edgecolor=ec,
                                  linewidth=lw, zorder=zorder))

    def _cubic_bezier(p0, p3, ctrl_scale=0.35, n=128):
        p0,p3 = np.asarray(p0,float), np.asarray(p3,float)
        p1,p2 = p0*ctrl_scale, p3*ctrl_scale
        t = np.linspace(0,1,n)[:,None]
        return (1-t)**3*p0 + 3*(1-t)**2*t*p1 + 3*(1-t)*t**2*p2 + t**3*p3

    def draw_chord(ax, a1s, a1e, a2s, a2e, color, alpha, n_arc=32, n_bez=128):
        arc1 = _arc_pts(a1s,a1e,R,n_arc); arc2 = _arc_pts(a2s,a2e,R,n_arc)
        b1   = _cubic_bezier(arc1[-1], arc2[0]); b2 = _cubic_bezier(arc2[-1], arc1[0])
        verts = np.vstack([arc1, b1, arc2, b2, arc1[:1]])
        rgba  = (*matplotlib.colors.to_rgb(color), alpha)
        ax.add_patch(plt.Polygon(verts, closed=True, facecolor=rgba,
                                  edgecolor="none", linewidth=0, zorder=1))

    def _rot_ha(angle_deg):
        a = angle_deg % 360
        if 90 < a < 270: return angle_deg+180, "right"
        return angle_deg, "left"

    def radial_text(ax, angle_deg, radius, text,
                    fontsize=7.5, color="#222222", bold=False, zorder=7):
        rot,ha = _rot_ha(angle_deg)
        rad = np.radians(angle_deg)
        ax.text(radius*np.cos(rad), radius*np.sin(rad), text,
                rotation=rot, ha=ha, va="center",
                fontsize=fontsize, color=color,
                fontweight="bold" if bold else "normal",
                rotation_mode="anchor", zorder=zorder)

    # ── Curved text: drawn after tight_layout(), see section ⑦ ───────────────────
    CURVED_LABELS = []  # (center_deg, radius, text, fontsize, color, bold, zorder)

    def draw_curved_text(ax, renderer, center_deg, radius, text,
                          fontsize=18, color="#222222", bold=False, zorder=8):
        """        Draws `text` letter by letter along an arc of radius `radius`, centered
        at `center_deg`, tangent to the circle. If the text would be upside down
        (rotation between 90° and 270°), it is flipped and the letters are laid
        out in the opposite order.
        """
        weight = "bold" if bold else "normal"
        prop = FontProperties(weight=weight, size=fontsize)

        widths_px = [renderer.get_text_width_height_descent(ch, prop, False)[0]
                     for ch in text]

        p0 = ax.transData.transform((0, 0))
        p1 = ax.transData.transform((1, 0))
        px_per_data = np.hypot(*(p1 - p0))

        widths_deg = [np.degrees((w / px_per_data) / radius) * CURVED_TEXT_TRACKING
                      for w in widths_px]
        total_span = sum(widths_deg)

        theta0 = (center_deg - 90) % 360
        flip = 90 < theta0 < 270

        if not flip:
            cur = center_deg + total_span / 2.0
            for ch, w in zip(text, widths_deg):
                c_ang = cur - w / 2.0
                rot = c_ang - 90
                rad = np.radians(c_ang)
                ax.text(radius*np.cos(rad), radius*np.sin(rad), ch,
                        fontsize=fontsize, fontweight=weight, color=color,
                        ha="center", va="center", rotation=rot,
                        rotation_mode="anchor", zorder=zorder)
                cur -= w
        else:
            cur = center_deg - total_span / 2.0
            for ch, w in zip(text, widths_deg):
                c_ang = cur + w / 2.0
                rot = c_ang + 90
                rad = np.radians(c_ang)
                ax.text(radius*np.cos(rad), radius*np.sin(rad), ch,
                        fontsize=fontsize, fontweight=weight, color=color,
                        ha="center", va="center", rotation=rot,
                        rotation_mode="anchor", zorder=zorder)
                cur += w

    # ═════════════════════════════════════════════════════════════════════════════
    #  ⑤  BINDER PHYLOGENETIC BRACKET
    # ═════════════════════════════════════════════════════════════════════════════
    binder_family = {b: fam for fam,info in PHYLO_GROUPS.items() for b in info["members"]}

    def draw_phylo_bracket(ax, group_name, members, image_path, label_color):
        present = [b for b in members if b in binder_seg]
        if not present: return
        g_s = min(binder_seg[b][0] for b in present)
        g_e = max(binder_seg[b][1] for b in present)
        g_m = (g_s+g_e)/2
        kw  = dict(color=label_color, solid_capstyle="butt", zorder=5)

        arc = _arc_pts(g_s, g_e, BRACK_R1, 256)  # ② bracket arc
        ax.plot(arc[:,0], arc[:,1], lw=BRACK_LW, **kw)

        for deg in (g_s, g_e):                   # ③ short radial ends of the bracket ("[")
            rad = np.radians(deg)              #    (they stop short of the ring, so as not to cut the names)
            r0 = BRACK_R1 - BRACK_TICK_LEN
            ax.plot([r0*np.cos(rad), BRACK_R1*np.cos(rad)],
                    [r0*np.sin(rad), BRACK_R1*np.sin(rad)], lw=BRACK_LW, **kw)

        # ④ title: stored here and drawn after tight_layout()
        # "\n" in the name splits the title into concentric lines (1st line outside).
        # When the curved text is flipped (bottom side, same test as draw_curved_text),
        # the top of the letters points to the center, so the 1st line goes inside.
        lines = group_name.split("\n")
        _flip = 90 < (g_m - 90) % 360 < 270
        for i, line in enumerate(lines):
            _k = i if _flip else (len(lines) - 1 - i)
            CURVED_LABELS.append(
                (g_m, BRACK_R1 + GRP_LABEL_R_GAP + _k * GRP_LABEL_LINE_DR, line,
                 FONT_GRP_LBL, label_color, True, 6)
            )

    # ═════════════════════════════════════════════════════════════════════════════
    #  ⑥  MHC SUPERCLASS BRACKETS
    # ═════════════════════════════════════════════════════════════════════════════
    def draw_mhc_super_bracket(ax, group_name, members, fill, edge):
        """Draw a coloured bracket for a group of MHC classes."""
        present = [m for m in members if m in MHC_PRESENT]
        if not present:
            return
        g_s = min(mhc_seg[m][0] for m in present)
        g_e = max(mhc_seg[m][1] for m in present)
        r_in = MHC_SUPER_R - SUPER_BAND_W/2
        r_out = MHC_SUPER_R + SUPER_BAND_W/2
        # draw coloured band
        draw_arc_band(ax, g_s, g_e, r_in, r_out, fc=fill, ec=edge, lw=0.8, zorder=6)
        # radial end lines
        kw = dict(color=edge, lw=0.8, solid_capstyle="butt", zorder=6)
        for deg in (g_s, g_e):
            rad = np.radians(deg)
            r0 = r_in - BRACK_TICK_LEN
            ax.plot([r0*np.cos(rad), r_out*np.cos(rad)],
                    [r0*np.sin(rad), r_out*np.sin(rad)], **kw)

    def draw_mhc_targets(ax):
        """Outer 'MHC Homologs' arc with a curved title above it."""
        g_s, g_e = mhc_start, mhc_end
        g_m = (g_s + g_e) / 2.0
        # arc line
        arc = _arc_pts(g_s, g_e, MHC_TARGETS_R, 256)
        ax.plot(arc[:,0], arc[:,1], color=MHC_BRACK_COLOR, lw=TARGETS_LW,
                solid_capstyle="butt", zorder=7)
        # small radial ticks at ends
        tick_len = 0.03
        for deg in (g_s, g_e):
            rad = np.radians(deg)
            r0 = MHC_TARGETS_R - tick_len
            r1 = MHC_TARGETS_R + tick_len
            ax.plot([r0*np.cos(rad), r1*np.cos(rad)],
                    [r0*np.sin(rad), r1*np.sin(rad)],
                    color=MHC_BRACK_COLOR, lw=1.2, solid_capstyle="butt", zorder=7)

        CURVED_LABELS.append(
            (g_m, MHC_TARGETS_R + MHC_LABEL_R_GAP, MHC_BRACK_LABEL,
             FONT_TARGETS_LBL, MHC_BRACK_COLOR, True, 7)
        )

    # ═════════════════════════════════════════════════════════════════════════════
    #  ⑦  FIGURE ASSEMBLY
    # ═════════════════════════════════════════════════════════════════════════════
    fig, ax = plt.subplots(figsize=(FIG_W, FIG_H))
    ax.set_aspect("equal")
    ax.set_xlim(-2.30, 2.50)
    ax.set_ylim(-2.50, 2.50)
    ax.axis("off")
    fig.patch.set_facecolor("white")

    # Layer 0 – chords (largest first so small chords stay visible)
    chord_list = [(CONNECTION_DATA[b].get(mhc,0), mhc, b)
                  for mhc in MHC_PRESENT for b in BINDER_ORDER
                  if CONNECTION_DATA[b].get(mhc,0)]
    chord_list.sort(key=lambda x: -x[0])
    for n, mhc, b in chord_list:
        draw_chord(ax, *mhc_chord_seg[mhc][b], *binder_chord_seg[b][mhc],
                   mhc_col(mhc), CHORD_ALPHA)

    # Layer 1 – MHC arc bands
    for mhc in MHC_PRESENT:
        col = mhc_col(mhc); a_s,a_e = mhc_seg[mhc]
        draw_arc_band(ax, a_s, a_e, R, R+ARC_W, fc=lighten(col,0.45), ec=col, lw=0.7, zorder=3)

    # Layer 2 – Binder arc bands (individual colors)
    for b in BINDER_ORDER:
        a_s,a_e = binder_seg[b]
        seg_color = BINDER_COLORS.get(b, BINDER_FALLBACK)
        draw_arc_band(ax, a_s, a_e, R, R+ARC_W,
                      fc=seg_color, ec=seg_color, lw=0.4, zorder=3)

    # Layer 3 – MHC labels
    for mhc in MHC_PRESENT:
        a_s,a_e = mhc_seg[mhc]
        radial_text(ax, (a_s+a_e)/2, R+ARC_W+0.035, mhc,
                    fontsize=FONT_MHC_LBL, color="#111111")

    # Layer 4 – Binder labels
    for b in BINDER_ORDER:
        a_s,a_e = binder_seg[b]; mid = (a_s+a_e)/2; n = BINDER_N[b]
        name = BINDER_LABEL_OVERRIDE.get(b, b)
        _, ha = _rot_ha(mid)
        lbl = name
        fs  = FONT_BND_LG if n>=8 else (FONT_BND_MD if n>=2 else FONT_BND_SM)
        radial_text(ax, mid, LBL_R, lbl, fontsize=fs)

    # Layer 5 – Binder group brackets (titles go to CURVED_LABELS)
    for gname, ginfo in PHYLO_GROUPS.items():
        draw_phylo_bracket(ax, gname, ginfo["members"],
                           ginfo.get("image"), ginfo.get("label_color","#333333"))

    # Layer 6 – MHC superclass brackets
    for gname, ginfo in MHC_SUPER_GROUPS.items():
        draw_mhc_super_bracket(ax, gname, ginfo["members"], ginfo["fill"], ginfo["edge"])

    # Layer 7 – Outer "MHC Homologs" arc (title goes to CURVED_LABELS)
    draw_mhc_targets(ax)

    # Layer 8 – Legend
    leg_handles = [
        mpatches.Patch(facecolor=lighten(mhc_col(m),0.45), edgecolor=mhc_col(m),
                       linewidth=0.9, label=m)
        for m in MHC_PRESENT
    ]
    ax.legend(handles=leg_handles, title="MHC class", title_fontsize=7.5,
              fontsize=7, frameon=True, framealpha=0.96, edgecolor="#CCCCCC",
              loc="upper right", bbox_to_anchor=(0.97,0.98),
              handlelength=1.3, handleheight=1.1, borderpad=0.7, labelspacing=0.5)

    ax.set_title("Binder × MHC Interface Connectivity",
                 fontsize=11, fontweight="normal", pad=20, color="#222222")

    plt.tight_layout()

    # Draw the curved titles now that the final layout is fixed
    fig.canvas.draw()
    _RENDERER = fig.canvas.get_renderer()
    for center_deg, radius, text, fontsize, color, bold, zorder in CURVED_LABELS:
        draw_curved_text(ax, _RENDERER, center_deg, radius, text,
                          fontsize=fontsize, color=color, bold=bold, zorder=zorder)

    os.makedirs(OUT_DIR, exist_ok=True)
    for ext in ("pdf","png"):
        fig.savefig(f"{OUT_DIR}/chord_diagram.{ext}", dpi=300, bbox_inches="tight",
                    transparent=True)
    plt.close(fig)
    print(f"✓  chord_diagram.pdf + .png  →  {OUT_DIR}/")


def add_arguments(p):
    pass


def main(args):
    OUT.mkdir(parents=True, exist_ok=True)
    chord_binder_mhc()
