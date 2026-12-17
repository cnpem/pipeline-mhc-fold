"""ChimeraX script (run with: open analysis/binders/chimerax/binder_photos.py)

Two modes:

1) Default (PDB_LIST empty): the files of
   results/representative_binders/*_mhc_complex.pdb (from
   `run.py representative-binders`) must already be open in the session.

2) PDB list (PDB_LIST filled in CONFIG, e.g. ["1ao7", "2vlj", "3hae"]): the
   script opens {MHC_BINDER_DIR}/{pdb}_mhc_complex.pdb for each ID and ignores
   whatever is already open.

chain_inventory.csv tells which chains are MHC, binder and groove ligand, and
REPRESENTATIVES_SUMMARY_CSV gives the class (color) and group name (output file
name) of each structure. A PDB that is not in the summary uses its own ID as
the group name and has no class color (a warning is logged).

Style:
  - MHC: solid cartoon, colored according to MHC_COLOR_MODE:
      "class"   (default) -- by class (COLOR_CLASS).
      "neutral" -- neutral gray (NEUTRAL_MHC_PALETTE, cycling by class), so
                   that only the binder carries an informative color.
    MHC_TRANSPARENCY controls the cartoon transparency (0 = opaque).
  - binder: solid cartoon, colored according to BINDER_COLOR_MODE:
      "fixed"    (default) -- BINDER_COLOR for every structure.
      "by_class" -- by binder_class (TCR, KIR, NKG2D, DARPin etc.), read from
                   INTERFACE_ANALYSIS_CSV and mapped through BINDER_COLORS.
                   A class with no color uses BINDER_COLOR_FALLBACK (with a
                   warning).
    Binder residues with no atom within CONTACT_CUTOFF Angstrom of the MHC are
    semitransparent (BINDER_FAR_TRANSPARENCY); interface residues are opaque
    (BINDER_NEAR_TRANSPARENCY).
  - groove ligand: semitransparent gray spheres.

One photo is then taken PER STRUCTURE, hiding the others, and saved as
{OUTPUT_DIR}/{group_name}.{IMG_FORMAT}. By default (VIEW_FIT_PER_MODEL=False)
the camera, zoom and orientation are left untouched, and the image height
follows the current aspect ratio of the ChimeraX window. For a 16:9 image, set
the WINDOW to that ratio before running."""

import colorsys
import csv
import os
import re
import sys

from chimerax.core.commands import run
from chimerax.atomic import AtomicStructure


# ============================== CONFIG ======================================

# ---- Paths ----
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))))   # repository root
from analysis.common import paths  # noqa: E402
REPRESENTATIVES_SUMMARY_CSV = str(paths.RESULTS / "representative_binders" / "representative_binders_summary.csv")
CHAIN_INVENTORY_CSV         = str(paths.BINDER_DATA / "chain_inventory.csv")
INTERFACE_ANALYSIS_CSV      = str(paths.BINDER_DATA / "interface_analysis_curated.csv")
MHC_BINDER_DIR              = str(paths.MHC_BINDER_DIR)
OUTPUT_DIR                  = str(paths.RESULTS / "binder_photos")

# ---- PDBs to photograph (PDB list mode) ----
# Leave empty ([]) for the default mode (structures already open).
# PDB IDs are case-insensitive and have no extension, e.g.:
#   PDB_LIST = ["1ao7", "2vlj", "3hae"]
PDB_LIST = []

# ---- Chain types (chain_inventory.probable_type) treated as groove ligand
# (not used in the binder<->MHC interface calculation) ----
LIGAND_TYPES = {"peptide", "lipid_or_glycolipid", "unknown_ligand"}

# ---- Lighting (global) ----
LIGHTING_STYLE = "soft"

# Depth cueing darkens/hides what is farther from the camera and is on by
# default in a new ChimeraX session. It is disabled here so that a binder on the
# far side of the MHC stays visible.
DEPTH_CUE = False

# ---- Cartoon / secondary structure (applied to both MHC and binder) ----
CARTOON_MODE_HELIX = "default"
CARTOON_ARROWS     = "true"
CARTOON_WIDTH      = 2.5
CARTOON_THICKNESS  = 1.0

# ---- Colors per mhc_class (mapped_class of the representatives CSV) ----
COLOR_CLASS = {
    "HLA Class Ia":     "#2878C8",
    "HLA Class Ib":     "#6BAEE0",
    "HLA Class Ia SC":  "#AAD0F0",
    "CD1":              "#C84820",
    "CD SC":            "#E07860",
    "OMCP":              "#F0A890",
    "EPCR":              "#158060",
    "MR1":              "#60C0A0",
    "MR1 SC":           "#30A080",
    "ZAG":              "#A06010",
    "FcRn":             "#808078",
    "MIC":              "#6058C8",
    "ULBP":             "#9090D8",
    "HFE":              "#C04070",
    "CPXV018":          "#A0A098",
    "UL18":             "#508010",
    "2L":               "#383836",
}

# ---- MHC: color mode ----
# "class"   -- by mapped_class, using COLOR_CLASS.
# "neutral" -- neutral gray for every MHC (NEUTRAL_MHC_PALETTE). Each
#              mapped_class takes one shade (alphabetical order, cycling); leave
#              a single color in the list for a uniform gray.
MHC_COLOR_MODE = "neutral"
NEUTRAL_MHC_PALETTE = ["#3B3B3B", "#5C5C5C", "#7D7D7D", "#9E9E9E", "#BFBFBF"]

# ---- MHC: cartoon transparency (0 = opaque) ----
MHC_TRANSPARENCY = 80   # %

# ---- Binder: color mode ----
# "fixed"    -- BINDER_COLOR for every structure.
# "by_class" -- by binder_class, read from INTERFACE_ANALYSIS_CSV and mapped
#               through BINDER_COLORS; a class with no color uses
#               BINDER_COLOR_FALLBACK (with a warning).
BINDER_COLOR_MODE = "by_class"
BINDER_COLOR             = "#C9A227"  # muted gold, used when BINDER_COLOR_MODE = "fixed"
CONTACT_CUTOFF            = 8.0        # Angstrom: radius of the binder<->MHC interface "zone"
BINDER_NEAR_TRANSPARENCY  = 0          # %: binder residues WITHIN the cutoff (interface)
BINDER_FAR_TRANSPARENCY   = 75         # %: binder residues OUTSIDE the cutoff

# ---- Binder: palette per binder_class (used when BINDER_COLOR_MODE =
# "by_class"). Keep it in sync with BINDER_COLORS in binders/chord_classes.py. ----
BINDER_COLORS = {
    "TCRα|β":            "#2E7D32",
    "TCRγ|δ":            "#81C784",
    "TCRδ|β":            "#4CAF50",
    "KIR3":               "#1E88E5",
    "NKG2D":              "#42A5F5",
    "KIR2":               "#1565C0",
    "CD94|NKG2A":         "#90CAF9",
    "AbH|AbL":            "#D84315",
    "scFv":               "#FF7043",
    "E3":                 "#4A148C",
    "Echo 11":            "#8E24AA",
    "Echo 18":            "#AB47BC",
    "Echo 30":            "#CE93D8",
    "Echo 6":              "#6A1B9A",
    "UL16":               "#7E57C2",
    "ALB":                "#AD1457",
    "TAPBP":              "#8D6E63",
    "CIDRα":              "#D81B60",
    "TFR":                "#F48FB1",
    "TNF":                "#5D4037",
    "Synthetic PfEMP1":   "#C2185B",

    "PfEMP1":             "#880E4F",
    "TRACeR-I":           "#616161",
    # Teal, distinct from the TCR greens, NK receptor blues, antibody
    # oranges/reds, viral purples and the pinks/browns of "Other".
    "DARPin":             "#00897B",
    "miBd": "#0EE8D2",

    # Viral binders, in the purple family (E3/Echo/UL16):
    # - VP90 (9oc7, 9wyd, 9nav, 9dbt): Human Astrovirus capsid spike protein, a
    #   viral ligand of FcRn (the receptor also bound by the echoviruses).
    # - US2 (1im3): human cytomegalovirus glycoprotein that targets HLA class I for
    #   degradation.
    "VP90":               "#7B1FA2",
    "US2":                "#512DA8",
    # Antibody formats, in the orange/red family (AbH|AbL, scFv):
    # - VHH (6v7z, 9hkq): nanobody (VHH domain of a camelid heavy-chain antibody).
    # - VHH|TCRa (6v80): the VHH nanobody co-crystallized with a full TCRαβ.
    "VHH":                "#BF360C",
    "VHH|TCRa":           "#FF5722",
    # - F7 (9tjx): Gla domain of coagulation factor VII bound to EPCR, the receptor
    #   also bound by CIDRα/PfEMP1; pink/brown family of "Other" (ALB, TAPBP, TFR,
    #   CIDRα, PfEMP1).
    "F7":                 "#EC407A",
    # - ALB|AbH (4n0u): ternary complex of FcRn, serum albumin and an engineered
    #   antibody Fc; the color blends the ALB pink and the AbH|AbL orange.
    "ALB|AbH":            "#C2394D",
}
BINDER_COLOR_FALLBACK = "#888888"

# ---- Binder: repeated classes (BINDER_COLOR_MODE = "by_class") ----
# When several photographed PDBs share a binder class, each repetition (2nd,
# 3rd, ...) is progressively lightened from the base color, so that the photos
# can be told apart.
BINDER_CLASS_REPEAT_LIGHTEN_STEP = 0.22   # lightening fraction per repetition
BINDER_CLASS_REPEAT_LIGHTEN_MAX  = 0.70   # lightening ceiling (keeps the color from turning white)

# ---- Binder: raw binder_class (INTERFACE_ANALYSIS_CSV) -> canonical label ----
# The CSV uses ASCII names with a variable chain order ("TCRa|TCRb"), while
# BINDER_COLORS uses Greek letters and a fixed order. A class not listed here is
# used directly as the label.
RAW_BINDER_CLASS_ALIASES = {
    "TCRa|TCRb": "TCRα|β",
    "TCRb|TCRa": "TCRα|β",
    "TCRg|TCRd": "TCRγ|δ",
    "TCRd|TCRg": "TCRγ|δ",
    "TCRd|TCRb": "TCRδ|β",
    "TCRb|TCRd": "TCRδ|β",
    "AbL|AbH":   "AbH|AbL",
}

# ---- Groove ligand (spheres) ----
LIGAND_RADIUS_DELTA = -0.5    # relative to the default vdW radius (size atomRadius)
LIGAND_COLOR         = "dark magenta"
LIGAND_TRANSPARENCY  = 70     # %

# ---- Individual photos ----
# If True, runs "view <spec> pad VIEW_PAD" on each structure before the photo
# (refits zoom/center, does NOT reorient the camera). If False, the camera is
# left untouched and the current framing is photographed.
VIEW_FIT_PER_MODEL = False
VIEW_PAD            = 0.05   # fractional margin around the structure in "view" (only if VIEW_FIT_PER_MODEL=True)

# Image width in pixels. The HEIGHT is left out on purpose: ChimeraX derives
# it from the CURRENT aspect ratio of the graphics window. Forcing both with a
# different ratio would show more or less of the scene than the window does.
IMG_WIDTH_PX          = 1920
SUPERSAMPLE          = 3      # antialiasing of the saved image
TRANSPARENT_BACKGROUND = False
IMG_FORMAT           = "png"

# =============================================================================


def _norm(s):
    return re.sub(r"[^A-Za-z0-9]+", "_", str(s)).strip("_")


def load_lookup_tables(session):
    """Reads the auxiliary CSVs without pandas (not shipped with the Python
    embedded in ChimeraX).

    REPRESENTATIVES_SUMMARY_CSV is optional: if the file does not exist,
    by_stem/by_pdb are empty and the caller infers the pdb_id from the file
    name, with no class/color (see main())."""
    by_stem = {}
    by_pdb = {}
    try:
        f = open(REPRESENTATIVES_SUMMARY_CSV, encoding="utf-8", newline="")
    except FileNotFoundError:
        session.logger.warning(
            f"binder_photos: {REPRESENTATIVES_SUMMARY_CSV} not found, "
            "models that are not in this CSV will have no class/color "
            "(pdb_id inferred from the file name).")
        f = None
    if f is not None:
        with f:
            for row in csv.DictReader(f):
                if not row.get("chosen_pdb"):
                    continue
                stem = os.path.splitext(row["output_file"])[0].lower()
                by_stem[stem] = row
                by_pdb[row["chosen_pdb"].lower()] = row

    # pdb_id (lowercase) -> {"mhc": set, "binder": set, "ligand": set} of raw_chain
    chains_by_pdb = {}
    with open(CHAIN_INVENTORY_CSV, encoding="utf-8", newline="") as f:
        for row in csv.DictReader(f):
            pdb_id = row["pdb_id"].lower()
            entry = chains_by_pdb.setdefault(pdb_id, {"mhc": set(), "binder": set(), "ligand": set()})
            ptype = row["probable_type"]
            if ptype == "mhc":
                entry["mhc"].add(row["raw_chain"])
            elif ptype == "binder":
                entry["binder"].add(row["raw_chain"])
            elif ptype in LIGAND_TYPES:
                entry["ligand"].add(row["raw_chain"])

    # pdb_id (lowercase) -> raw binder_class (INTERFACE_ANALYSIS_CSV), only used
    # when BINDER_COLOR_MODE = "by_class".
    binder_class_by_pdb = {}
    try:
        f = open(INTERFACE_ANALYSIS_CSV, encoding="utf-8", newline="")
    except FileNotFoundError:
        if BINDER_COLOR_MODE == "by_class":
            session.logger.warning(
                f"binder_photos: {INTERFACE_ANALYSIS_CSV} not found -- "
                "BINDER_COLOR_MODE='by_class' will use BINDER_COLOR_FALLBACK for everything.")
        f = None
    if f is not None:
        with f:
            for row in csv.DictReader(f):
                bc = (row.get("binder_class") or "").strip()
                if bc:
                    binder_class_by_pdb[row["pdb_id"].lower()] = bc

    return by_stem, by_pdb, chains_by_pdb, binder_class_by_pdb


def resolve_group(model, by_stem):
    stem = re.sub(r"\.pdb$", "", str(model.name), flags=re.IGNORECASE).lower()
    return by_stem.get(stem)


def infer_pdb_id_from_name(name):
    """Fallback when the model is not in the representatives CSV: takes the
    pdb_id from the file name, removing the _mhc_complex suffix if present."""
    stem = re.sub(r"\.pdb$", "", str(name), flags=re.IGNORECASE)
    stem = re.sub(r"_mhc_complex$", "", stem, flags=re.IGNORECASE)
    return stem.lower()


def open_structures_from_pdb_list(session, pdb_list):
    """Opens {MHC_BINDER_DIR}/{pdb}_mhc_complex.pdb for each PDB of the list and
    returns [(pdb_id, model), ...]. Missing files are reported and skipped."""
    opened = []
    for pdb_id in pdb_list:
        pdb_id = str(pdb_id).strip().lower()
        if not pdb_id:
            continue
        path = os.path.join(MHC_BINDER_DIR, f"{pdb_id}_mhc_complex.pdb")
        if not os.path.isfile(path):
            session.logger.warning(
                f"binder_photos: file not found for pdb='{pdb_id}': {path}, skipping.")
            continue
        models = run(session, f'open "{path}"')
        if not models:
            session.logger.warning(f"binder_photos: failed to open {path}, skipping.")
            continue
        opened.append((pdb_id, models[0]))
    return opened


def chains_by_type(chains_by_pdb, pdb_id):
    entry = chains_by_pdb.get(pdb_id.lower(), {"mhc": set(), "binder": set(), "ligand": set()})
    return sorted(entry["mhc"]), sorted(entry["binder"]), sorted(entry["ligand"])


def chain_spec(model_spec, chain_ids):
    if not chain_ids:
        return None
    return " ".join(f"{model_spec}/{c}" for c in chain_ids)


_NEUTRAL_MHC_CLASS_ORDER = sorted(COLOR_CLASS.keys())


def get_mhc_color(mapped_class):
    if MHC_COLOR_MODE == "neutral":
        if not NEUTRAL_MHC_PALETTE:
            return None
        if mapped_class in _NEUTRAL_MHC_CLASS_ORDER:
            idx = _NEUTRAL_MHC_CLASS_ORDER.index(mapped_class) % len(NEUTRAL_MHC_PALETTE)
        else:
            idx = 0
        return NEUTRAL_MHC_PALETTE[idx]
    return COLOR_CLASS.get(mapped_class) if mapped_class else None


def _hex_to_rgb01(hex_color):
    hex_color = hex_color.lstrip("#")
    return tuple(int(hex_color[i:i + 2], 16) / 255 for i in (0, 2, 4))


def _rgb01_to_hex(rgb):
    return "#" + "".join(f"{round(max(0.0, min(1.0, c)) * 255):02X}" for c in rgb)


def _lighten_hex(hex_color, factor):
    """Reduces the saturation and increases the brightness (HSV) proportionally
    to factor (0-1)."""
    r, g, b = _hex_to_rgb01(hex_color)
    h, s, v = colorsys.rgb_to_hsv(r, g, b)
    r2, g2, b2 = colorsys.hsv_to_rgb(h, s * (1 - factor), min(1.0, v + factor * 0.35))
    return _rgb01_to_hex((r2, g2, b2))


def get_binder_color(session, pdb_id, group_name, binder_class_by_pdb, binder_color_usage):
    if BINDER_COLOR_MODE != "by_class":
        return BINDER_COLOR

    raw = binder_class_by_pdb.get(pdb_id.lower()) if pdb_id else None
    if not raw:
        session.logger.warning(
            f"[{group_name}] binder_class not found in {INTERFACE_ANALYSIS_CSV} "
            f"for pdb={pdb_id}, using BINDER_COLOR_FALLBACK.")
        key, base_color = "__fallback__", BINDER_COLOR_FALLBACK
    else:
        canonical = RAW_BINDER_CLASS_ALIASES.get(raw, raw)
        color = BINDER_COLORS.get(canonical)
        if color is None:
            session.logger.warning(
                f"[{group_name}] binder_class '{raw}' (label '{canonical}') has no color in "
                "BINDER_COLORS, using BINDER_COLOR_FALLBACK -- consider adding a color "
                "for this class.")
            key, base_color = "__fallback__", BINDER_COLOR_FALLBACK
        else:
            key, base_color = canonical, color

    # Repeated class in this run: lighten progressively (see
    # BINDER_CLASS_REPEAT_LIGHTEN_STEP).
    occurrence = binder_color_usage.get(key, 0)
    binder_color_usage[key] = occurrence + 1
    if occurrence == 0:
        return base_color

    factor = min(BINDER_CLASS_REPEAT_LIGHTEN_MAX, occurrence * BINDER_CLASS_REPEAT_LIGHTEN_STEP)
    varied_color = _lighten_hex(base_color, factor)
    session.logger.info(
        f"[{group_name}] binder_class '{key}' repeated in this run (occurrence "
        f"#{occurrence + 1}) -- lightening {base_color} -> {varied_color} to tell it "
        "apart from the other photos of the same class.")
    return varied_color


def style_structure(session, model, pdb_id, group_name, mapped_class, mhc_chains,
                     binder_chains, ligand_chains, binder_class_by_pdb, binder_color_usage):
    spec = model.atomspec

    # ---- MHC: solid cartoon, class or neutral color (MHC_COLOR_MODE) ----
    mhc_spec = chain_spec(spec, mhc_chains)
    if mhc_spec:
        run(session, f"cartoon {mhc_spec}")
        run(session,
            f"cartoon style {mhc_spec} & protein "
            f"modeHelix {CARTOON_MODE_HELIX} arrows {CARTOON_ARROWS} "
            f"width {CARTOON_WIDTH} thickness {CARTOON_THICKNESS}")
        run(session, f"hide {mhc_spec} & sideonly target a")
        color = get_mhc_color(mapped_class)
        if color is None:
            session.logger.warning(f"binder_photos: no color in COLOR_CLASS for '{mapped_class}'.")
        else:
            run(session, f"color {mhc_spec} {color}")
        # target c = cartoon/ribbon (see the binder block below)
        run(session, f"transparency {mhc_spec} {MHC_TRANSPARENCY} target c")

    # ---- binder: solid cartoon, fixed or per-class color (BINDER_COLOR_MODE);
    # outside the interface cutoff = semitransparent ----
    binder_spec = chain_spec(spec, binder_chains)
    if binder_spec:
        run(session, f"cartoon {binder_spec}")
        run(session,
            f"cartoon style {binder_spec} & protein "
            f"modeHelix {CARTOON_MODE_HELIX} arrows {CARTOON_ARROWS} "
            f"width {CARTOON_WIDTH} thickness {CARTOON_THICKNESS}")
        run(session, f"hide {binder_spec} & sideonly target a")
        binder_color = get_binder_color(session, pdb_id, group_name, binder_class_by_pdb, binder_color_usage)
        run(session, f"color {binder_spec} {binder_color}")
        # target c = cartoon/ribbon: without a target, "transparency" only affects
        # SURFACES.
        run(session, f"transparency {binder_spec} {BINDER_NEAR_TRANSPARENCY} target c")

        if mhc_spec:
            far_binder = f"{binder_spec} & ~({mhc_spec} :< {CONTACT_CUTOFF})"
            run(session, f"transparency {far_binder} {BINDER_FAR_TRANSPARENCY} target c")

    # ---- groove ligand: spheres ----
    ligand_spec = chain_spec(spec, ligand_chains)
    if ligand_spec:
        run(session, f"hide {ligand_spec} target c")
        run(session, f"show {ligand_spec} target a")
        run(session, f"style {ligand_spec} sphere")
        run(session, f"size {ligand_spec} atomRadius {LIGAND_RADIUS_DELTA:+}")
        run(session, f"color {ligand_spec} {LIGAND_COLOR}")
        run(session, f"transparency {ligand_spec} {LIGAND_TRANSPARENCY} target a")


def capture_individual_photos(session, models_info):
    os.makedirs(OUTPUT_DIR, exist_ok=True)
    all_specs = [info["model"].atomspec for info in models_info]

    for info in models_info:
        spec = info["model"].atomspec
        others = " ".join(s for s in all_specs if s != spec)
        if others:
            run(session, f"hide {others} models")
        run(session, f"show {spec} models")
        if VIEW_FIT_PER_MODEL:
            run(session, f"view {spec} pad {VIEW_PAD}")

        out_path = os.path.join(OUTPUT_DIR, f"{info['group_name']}.{IMG_FORMAT}")
        cmd = f'save "{out_path}" width {IMG_WIDTH_PX} supersample {SUPERSAMPLE}'
        if TRANSPARENT_BACKGROUND:
            cmd += " transparentBackground true"
        run(session, cmd)
        print(f"[{info['group_name']}] saved -> {out_path}")

    if all_specs:
        run(session, f"show {' '.join(all_specs)} models")


def main(session):
    run(session, f"lighting {LIGHTING_STYLE}")
    run(session, f"lighting depthCue {'true' if DEPTH_CUE else 'false'}")

    by_stem, by_pdb, chains_by_pdb, binder_class_by_pdb = load_lookup_tables(session)

    if PDB_LIST:
        pairs = open_structures_from_pdb_list(session, PDB_LIST)
        if not pairs:
            session.logger.warning("binder_photos: no file opened from PDB_LIST.")
            return
    else:
        structs = session.models.list(type=AtomicStructure)
        if not structs:
            session.logger.warning("binder_photos: no atomic structure open.")
            return
        pairs = [(None, model) for model in structs]

    models_info = []
    binder_color_usage = {}
    for pdb_hint, model in pairs:
        if pdb_hint is not None:
            # PDB list mode: look the pdb_id up in the representatives CSV; if absent,
            # use the pdb_id as the group name, with no class/color.
            row = by_pdb.get(pdb_hint)
            pdb_id = pdb_hint
            if row is None:
                session.logger.warning(
                    f"binder_photos: pdb='{pdb_id}' not found in "
                    f"{REPRESENTATIVES_SUMMARY_CSV} (chosen_pdb), continuing with no class/color.")
                mapped_class = None
                group_name = _norm(pdb_id)
            else:
                mapped_class = row["mapped_class"]
                group_name = _norm(row["analysis_group"])
        else:
            row = resolve_group(model, by_stem)
            if row is None:
                pdb_id = infer_pdb_id_from_name(model.name)
                session.logger.warning(
                    f"binder_photos: model {model.atomspec} "
                    f"(name={model.name}) not found in {REPRESENTATIVES_SUMMARY_CSV}, "
                    f"using pdb_id='{pdb_id}' inferred from the file "
                    "name, with no class/color.")
                mapped_class = None
                group_name = _norm(pdb_id)
            else:
                pdb_id       = str(row["chosen_pdb"])
                mapped_class = row["mapped_class"]
                group_name   = _norm(row["analysis_group"])

        mhc_chains, binder_chains, ligand_chains = chains_by_type(chains_by_pdb, pdb_id)
        if not mhc_chains:
            session.logger.warning(f"[{group_name}] no MHC chain in chain_inventory for pdb={pdb_id}.")
        if not binder_chains:
            session.logger.warning(f"[{group_name}] no binder chain in chain_inventory for pdb={pdb_id}.")

        style_structure(session, model, pdb_id, group_name, mapped_class, mhc_chains,
                         binder_chains, ligand_chains, binder_class_by_pdb, binder_color_usage)
        models_info.append({"model": model, "group_name": group_name})

    capture_individual_photos(session, models_info)
    print("Done.")


main(session)  # noqa: F821  -- 'session' is provided by ChimeraX
