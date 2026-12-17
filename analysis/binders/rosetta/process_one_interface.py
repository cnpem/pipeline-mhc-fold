#!/usr/bin/env python3
"""process_one_interface.py

Processes ONE sub-interface (pdb_id + interface_type) in an isolated process,
so that a Rosetta segfault only loses this sub-interface.

Each step prints a line BEFORE running: if the process dies, the log shows the
last call attempted.

Usage: python process_one_interface.py <args.json>

args.json contains:
  pdb_id, interface_type, interface_string, side1_chains, side2_chains,
  is_safe, run_alascan, clean_path, checkpoint_path, hotspot_checkpoint_path,
  common_meta (dict)"""
import os
import sys
import json
import pandas as pd
import pyrosetta
from pyrosetta.rosetta.protocols.analysis import InterfaceAnalyzerMover
from pyrosetta.rosetta.protocols.simple_filters import ContactMolecularSurfaceFilter
from pyrosetta.rosetta.core.select.residue_selector import ChainSelector

EXTRA_IAM_FIELDS = [
    "aromatic_dG_fraction", "aromatic_dSASA_fraction", "aromatic_nres",
    "dG_dSASA_ratio", "dhSASA_sc", "dhSASA_rel_by_charge", "gly_dG",
    "crossterm_interface_energy_dSASA_ratio", "centroid_dG",
]

CMS_FILTERED_AREA, CMS_DISTANCE_WEIGHT = 0.0, 0.5
CMS_QUICK, CMS_VERBOSE, CMS_USE_ROSETTA_RADII = False, False, False

COLS = [
    "pdb_id", "interface_type", "interface_string", "risky_ligand_subtype", "was_relaxed",
    "dG_total", "dG_side1", "dG_side2",
    "dSASA_total", "dSASA_side1", "dSASA_side2", "dSASA_sc_total",
    "sc_value", "packstat", "contact_molecular_surface",
    "interface_hbonds", "delta_unsat_hbonds", "hbond_E_fraction",
    "nres_interface_total", "nres_interface_side1", "nres_interface_side2",
    "complexed_SASA", "separated_SASA",
    "complex_total_energy", "crossterm_interface_energy",
] + [f"{field}{suffix}" for field in EXTRA_IAM_FIELDS for suffix in ("", "_side1", "_side2")] \
  + ["binder_class", "mhc_class", "mhc_superclass"]


def log(tag, msg):
    print(f"    [{tag}] {msg}", flush=True)


def main():
    with open(sys.argv[1]) as f:
        args = json.load(f)

    pdb_id                  = args["pdb_id"]
    interface_type          = args["interface_type"]
    interface_string        = args["interface_string"]
    side1_chains            = args["side1_chains"]
    side2_chains            = args["side2_chains"]
    is_safe                 = args["is_safe"]
    clean_path              = args["clean_path"]
    checkpoint_path         = args["checkpoint_path"]
    hotspot_checkpoint_path = args["hotspot_checkpoint_path"]
    common_meta             = args["common_meta"]
    was_relaxed             = args.get("was_relaxed", None)

    tag = f"{pdb_id}][{interface_type}"

    log(tag, "pyrosetta.init()...")
    pyrosetta.init(options=(
        "-mute all "
        "-ignore_unrecognized_res true "
        "-ignore_zero_occupancy false "
        "-load_PDB_components true "
        "-packstat::oversample 100 "
    ))

    log(tag, "pose_from_pdb()...")
    pose = pyrosetta.pose_from_pdb(clean_path)

    # Uses the interface STRING constructor, which makes the IAM analyze the right
    # interface however many jumps the fold tree has. The jump-number constructor
    # fails silently with 3+ physical chains, because JD2 is not active in the
    # isolated subprocess ("No Interface detected", all fields zero).
    log(tag, f"InterfaceAnalyzerMover('{interface_string}') -- STRING constructor...")
    iam = InterfaceAnalyzerMover(interface_string)

    log(tag, f"set_compute_packstat({is_safe})...")
    iam.set_compute_packstat(is_safe)

    log(tag, "set_compute_interface_sc(True)...")
    iam.set_compute_interface_sc(True)

    log(tag, "set_calc_hbond_sasaE(True)...")
    iam.set_calc_hbond_sasaE(True)

    # pack_separated=True repacks the side chains of the separated partners before
    # recomputing the energy, so that data.dG[] reflects Rosetta's dG_separated with
    # repacking, as recommended by the documentation.
    log(tag, "set_pack_separated(True)...")
    iam.set_pack_separated(True)

    log(tag, "set_pack_input(False)...")
    iam.set_pack_input(False)

    log(tag, "iam.apply(pose)...")
    iam.apply(pose)

    log(tag, "iam.get_all_data()...")
    data = iam.get_all_data()

    # When the IAM detects no interface it returns zeros in every field without
    # raising. Catch it and record it in skipped.csv instead of writing zeros.
    log(tag, "validating the result...")
    if data.dG[1] == 0.0 and data.dSASA[1] == 0.0 and data.interface_nres[1] == 0:
        raise RuntimeError(
            f"IAM returned zeros in every field -- probable silent internal "
            f"Rosetta failure (interface not detected or No atoms defined). "
            f"See the full log for details."
        )

    log(tag, "extracting the basic fields of data...")
    row = {
        "pdb_id": pdb_id, "interface_type": interface_type,
        "interface_string": interface_string, "risky_ligand_subtype": not is_safe,
        "was_relaxed": was_relaxed,
        "dG_total": data.dG[1], "dG_side1": data.dG[2], "dG_side2": data.dG[3],
        "dSASA_total": data.dSASA[1], "dSASA_side1": data.dSASA[2], "dSASA_side2": data.dSASA[3],
        "dSASA_sc_total": data.dSASA_sc[1],
        "sc_value": data.sc_value,
        "packstat": data.packstat if is_safe else None,
        "interface_hbonds": data.interface_hbonds,
        "delta_unsat_hbonds": data.delta_unsat_hbonds,
        "hbond_E_fraction": data.hbond_E_fraction,
        "nres_interface_total": data.interface_nres[1],
        "nres_interface_side1": data.interface_nres[2],
        "nres_interface_side2": data.interface_nres[3],
        "complexed_SASA": data.complexed_SASA, "separated_SASA": data.separated_SASA,
        "complex_total_energy": data.complex_total_energy[1],
        "crossterm_interface_energy": data.crossterm_interface_energy,
    }

    # These fields are 3-position vectors in Rosetta (1=total, 2=side1, 3=side2),
    # like dG/dSASA above.
    for field in EXTRA_IAM_FIELDS:
        try:
            val = getattr(data, field)
            if hasattr(val, "__len__") and not isinstance(val, (str, bytes)):
                row[field] = val[1]
                row[f"{field}_side1"] = val[2]
                row[f"{field}_side2"] = val[3]
            else:
                row[field] = val
                row[f"{field}_side1"] = None
                row[f"{field}_side2"] = None
        except AttributeError:
            row[field] = None
            row[f"{field}_side1"] = None
            row[f"{field}_side2"] = None
        except (IndexError, TypeError) as e:
            log(tag, f"WARNING: field '{field}' with an unexpected format ({e}) -- set to None")
            row[field] = None
            row[f"{field}_side1"] = None
            row[f"{field}_side2"] = None
    row.update(common_meta)

    cms_value = None
    if is_safe:
        log(tag, "ChainSelector(side1)...")
        selector1 = ChainSelector(",".join(side1_chains))
        log(tag, "ChainSelector(side2)...")
        selector2 = ChainSelector(",".join(side2_chains))
        log(tag, "ContactMolecularSurfaceFilter() -- constructor...")
        cms_filter = ContactMolecularSurfaceFilter(
            CMS_FILTERED_AREA, CMS_DISTANCE_WEIGHT, CMS_QUICK, CMS_VERBOSE,
            selector1, selector2, CMS_USE_ROSETTA_RADII,
        )
        log(tag, "cms_filter.compute(pose)...")
        cms_value = cms_filter.compute(pose)
    row["contact_molecular_surface"] = cms_value

    log(tag, "writing the row to the checkpoint...")
    df_tmp = pd.DataFrame([row], columns=COLS)
    df_tmp.to_csv(checkpoint_path, mode="a", header=not os.path.exists(checkpoint_path), index=False)

    log(tag, "OK -- finished without errors")
    return 0


if __name__ == "__main__":
    sys.exit(main())
