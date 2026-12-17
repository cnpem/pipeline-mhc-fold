#!/usr/bin/env python3

import re
import argparse
import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt

# ------------------------------------------------------------
# All possible amino acids
# ------------------------------------------------------------
AA_FULLNAME = {
    'ALA': 'Alanine', 'ARG': 'Arginine', 'ASN': 'Asparagine',
    'ASP': 'Aspartic acid', 'CYS': 'Cysteine', 'GLN': 'Glutamine',
    'GLU': 'Glutamic acid', 'GLY': 'Glycine', 'HIS': 'Histidine',
    'ILE': 'Isoleucine', 'LEU': 'Leucine', 'LYS': 'Lysine',
    'MET': 'Methionine', 'PHE': 'Phenylalanine', 'PRO': 'Proline',
    'SER': 'Serine', 'THR': 'Threonine', 'TRP': 'Tryptophan',
    'TYR': 'Tyrosine', 'VAL': 'Valine'
}

# ------------------------------------------------------------
# Dayhoff order
# ------------------------------------------------------------
AA_ORDER = [
    'CYS',
    'GLY', 'SER', 'THR', 'ALA', 'PRO',
    'ASP', 'GLU', 'ASN', 'GLN',
    'ARG', 'HIS', 'LYS',
    'LEU', 'VAL', 'MET', 'ILE',
    'TYR', 'PHE', 'TRP'
]

ORDERED_CLASSES = [
    "HLA Class Ia",
    "HLA Class Ia SC",
    "HLA Class Ib",
    "MR1",
    "MR1 SC",
    "CD1",
    "CD1 SC",
    "CD1 chimera",
    "EPCR",
    "ZAG",
    "HFE",
    "FcRn",
    "MIC",
    "ULBP",
    "UL18",
    "OMPC",
    "2L"
]

GROUP_COLORS = {
    'CYS': '#C75C1A',
    'GLY': '#1B5E20', 'SER': '#1B5E20', 'THR': '#1B5E20',
    'ALA': '#1B5E20', 'PRO': '#1B5E20',
    'ASP': '#8B1E3F', 'GLU': '#8B1E3F', 'ASN': '#8B1E3F', 'GLN': '#8B1E3F',
    'ARG': '#005F73', 'HIS': '#005F73', 'LYS': '#005F73',
    'LEU': '#2F2F2F', 'VAL': '#2F2F2F', 'MET': '#2F2F2F', 'ILE': '#2F2F2F',
    'TYR': '#8C6D1F', 'PHE': '#8C6D1F', 'TRP': '#8C6D1F'
}

# ------------------------------------------------------------
# Class merging (edit here as needed)
# ------------------------------------------------------------
# Key   = name of the merged class (shown in the heatmap)
# Value = list of classes (names exactly as they appear after "Group:" in
#         the .txt file) combined by a simple per-residue mean
#
# Example:
# MERGE_CLASSES = {
#     "HLA Class Ia (all)": ["HLA Class Ia", "HLA Class Ia SC"],
#     "CD1 (all)": ["CD1", "CD1 SC", "CD1 chimera"],
# }
MERGE_CLASSES = {
    "HLA Class Ia": ["HLA Class Ia", "HLA Class Ia SC"],
    "MR1" : ["MR1", "MR1 SC"],
    "CD1" : ["CD1", "CD SC", "CD chimera"]
    # "Merged class": ["Class 1", "Class 2"],
}


def merge_classes(data, merge_map):
    """    Combines (simple mean) the values of the classes listed in merge_map into
    merged classes. Classes consumed by a merge are removed from the result;
    classes not mentioned in merge_map are left unchanged.
    """
    if not merge_map:
        return data

    merged_data = dict(data)  # shallow copy
    to_remove = set()
    to_add = {}

    for new_class, originals in merge_map.items():
        present = [c for c in originals if c in data]
        missing = [c for c in originals if c not in data]

        if missing:
            print(f"Warning: classes not found for '{new_class}': {missing}")

        if not present:
            print(f"Warning: no class found to build '{new_class}', skipping.")
            continue

        df_subset = pd.DataFrame([data[c] for c in present])
        averaged = df_subset.mean(axis=0).to_dict()

        to_add[new_class] = averaged
        # Only mark for removal the classes that are NOT the merged class itself
        # (the merged name may coincide with one of its members, e.g.
        # "HLA Class Ia": ["HLA Class Ia", "HLA Class Ia SC"])
        to_remove.update(c for c in present if c != new_class)

    # Remove the consumed classes first...
    for c in to_remove:
        merged_data.pop(c, None)

    # ...then store the merged classes
    merged_data.update(to_add)

    return merged_data


def parse_txt(txt_file):
    data = {}
    current_group = None

    with open(txt_file, "r") as f:
        for line in f:
            line = line.strip()

            if line.startswith("Group:"):
                current_group = line.replace("Group:", "").strip()
                data[current_group] = {aa: 0.0 for aa in AA_ORDER}

            match = re.match(r".+\((\w{3})\)\s*:\s*([\d\.]+)%", line)
            if match and current_group:
                aa = match.group(1)
                value = float(match.group(2))
                if aa in AA_ORDER:
                    data[current_group][aa] = value

    return data


def plot_heatmap(data, title, output_path):
    df = pd.DataFrame.from_dict(data, orient="index")
    df = df[AA_ORDER]

    # Keep only classes present in dataframe, preserving canonical order
    ordered = [c for c in ORDERED_CLASSES if c in df.index]
    # Append any class not in ORDERED_CLASSES (so nothing is dropped),
    # including the classes created via MERGE_CLASSES
    ordered += [c for c in df.index if c not in ordered]
    df = df.loc[ordered]

    plt.figure(figsize=(14, 6))

    sns.heatmap(
        df,
        cmap="viridis",
        linewidths=0.5,
        linecolor="white",
        cbar_kws={"label": "Percentage (%)"}
    )

    ax = plt.gca()
    for tick_label in ax.get_xticklabels():
        aa = tick_label.get_text()
        if aa in GROUP_COLORS:
            tick_label.set_color(GROUP_COLORS[aa])

    plt.title(title)
    plt.xticks(rotation=45, ha="right")
    plt.yticks(rotation=0)
    plt.tight_layout()
    plt.savefig(output_path, dpi=300, bbox_inches="tight")
    plt.close()
    print(f"Saved: {output_path}")


def main(argv=None):
    parser = argparse.ArgumentParser(
        description="Plot amino acid composition heatmap from helix_statistics txt file."
    )
    parser.add_argument(
        "--input", required=True,
        help="Path to helix_statistics_*.txt file (output of get_helix_aminoacids.py)."
    )
    parser.add_argument(
        "--output", required=True,
        help="Path for the output PNG file."
    )
    parser.add_argument(
        "--title", default="Amino Acid Composition per Class",
        help="Plot title (default: 'Amino Acid Composition per Class')."
    )
    args = parser.parse_args(argv)

    data = parse_txt(args.input)
    if not data:
        raise ValueError(f"No groups found in {args.input}. Check file format.")

    data = merge_classes(data, MERGE_CLASSES)

    plot_heatmap(data, args.title, args.output)


if __name__ == "__main__":
    main()