"""MHC / binder classes: palette, ordering and label normalization.

COLOR_CLASS and the binder_class normalization rules shared by the analyses."""
import re

import pandas as pd

# --------------------------------------------------------------------------
# Fixed palette per MHC class (mapped_class / mhc_class)
# --------------------------------------------------------------------------
COLOR_CLASS = {
    "HLA Class Ia":     "#2878C8",
    "HLA Class Ib":     "#6BAEE0",
    "HLA Class Ia SC":  "#AAD0F0",
    "CD1":              "#C84820",
    "CD SC":            "#E07860",
    "OMCP":             "#F0A890",
    "EPCR":             "#158060",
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
MHC_CLASS_ORDER = list(COLOR_CLASS.keys())

# Short labels used in the chord diagram (same colors).
SHORT_LABEL = {
    "HLA Class Ia": "HLA Ia",
    "HLA Class Ib": "HLA Ib",
    "HLA Class Ia SC": "HLA Ia SC",
    "CD SC": "CD1 SC",
}
COLOR_CLASS_SHORT = {SHORT_LABEL.get(k, k): v for k, v in COLOR_CLASS.items()}

FALLBACK_COLOR = "#888888"


def class_from_filename(c):
    """'HLA_Class_Ia' -> 'HLA Class Ia' (per-class file names)."""
    return c.replace("_", " ")


def safe_class_name(cls):
    """'HLA Class Ia' -> 'HLA_Class_Ia' (file name)."""
    return cls.replace(" ", "_").replace("/", "_").replace("-", "_")


# --------------------------------------------------------------------------
# binder_class
# --------------------------------------------------------------------------
TCR_GREEK_LETTER_MAP = {
    "TCRa": "TCRα",
    "TCRb": "TCRβ",
    "TCRg": "TCRγ",
    "TCRd": "TCRδ",
}


def sort_binder_chains(binder_class):
    """'TCRb|TCRa' -> 'TCRa|TCRb' (canonical chain order)."""
    return "|".join(sorted(str(binder_class).split("|"))) if pd.notna(binder_class) else binder_class


def fix_tcr_greek_letters(binder_class):
    """TCRa/b/g/d -> TCRα/β/γ/δ, token a token."""
    if pd.isna(binder_class):
        return binder_class
    tokens = str(binder_class).split("|")
    return "|".join(TCR_GREEK_LETTER_MAP.get(t, t) for t in tokens)


def normalize_binder_class(binder_class):
    """Sorts the chains and applies the Greek letters."""
    return fix_tcr_greek_letters(sort_binder_chains(binder_class))


# Biological binder families (order of the groups in the figures)
BINDER_FAMILY_RULES = [
    ("TCR",         r"TCR"),
    ("NK receptor", r"KIR|NKG|CD94"),
    ("Antibody",    r"\bAb[HL]\b|scFv"),
    ("Viral",       r"Capsid|\bUS\d+\b|\bUL\d+\b|\bE\d\b|Echo"),
]
BINDER_FAMILY_ORDER = ["TCR", "NK receptor", "Antibody", "Viral", "Malaria", "Other"]


def get_binder_family(binder_class, rules=BINDER_FAMILY_RULES):
    s = str(binder_class)
    for family, pattern in rules:
        if re.search(pattern, s, flags=re.IGNORECASE):
            return family
    return "Other"


# Fixed mhc_class order (normalized labels) used in the binder figures
MHC_CLASS_ORDER_RAW = [
    "HLA Ia", "HLA Ib", "CD1", "MR1", "EPCR", "ZAG", "HFE", "FCRN",
    "MIC", "ULBP", "UL18", "OMPC", "2L", "Synthetic PfEMP1", "PfEMP1",
]


def normalize_mhc_label(s):
    s = str(s).upper()
    s = s.replace("CLASS", "")
    s = re.sub(r"[^A-Z0-9]", "", s)
    if s == "OMPC":
        s = "OMCP"
    return s


MHC_CLASS_RANK = {normalize_mhc_label(x): i for i, x in enumerate(MHC_CLASS_ORDER_RAW)}


def mhc_sort_key(mhc_class_value):
    return MHC_CLASS_RANK.get(normalize_mhc_label(mhc_class_value), len(MHC_CLASS_RANK))
