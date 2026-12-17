#!/usr/bin/env python3
"""relax_one_pdb.py

Runs FastRelax on the WHOLE structure (all chains, before the split into
sub-interfaces) and saves the relaxed PDB. Runs as an isolated subprocess;
process_one_pdb.py handles a crash.

Usage: python relax_one_pdb.py <input_pdb> <output_pdb> <n_repeats>"""
import sys
import pyrosetta
from pyrosetta.rosetta.protocols.relax import FastRelax
from pyrosetta.rosetta.core.kinematics import MoveMap


def log(msg):
    print(f"    [relax] {msg}", flush=True)


def main():
    input_pdb, output_pdb, n_repeats = sys.argv[1], sys.argv[2], int(sys.argv[3])

    log("pyrosetta.init()...")
    pyrosetta.init(options=(
        "-mute all "
        "-ignore_unrecognized_res true "
        "-ignore_zero_occupancy false "
        "-load_PDB_components true "
    ))

    log(f"pose_from_pdb({input_pdb})...")
    pose = pyrosetta.pose_from_pdb(input_pdb)

    log("get_fa_scorefxn()...")
    sfxn = pyrosetta.get_fa_scorefxn()

    log("building the MoveMap (bb=chi=jump=True)...")
    movemap = MoveMap()
    movemap.set_bb(True)
    movemap.set_chi(True)
    movemap.set_jump(True)

    log(f"FastRelax(scorefxn, standard_repeats={n_repeats}) -- constructor...")
    fast_relax = FastRelax(sfxn, n_repeats)
    fast_relax.set_movemap(movemap)

    log("fast_relax.apply(pose)... (longest step)")
    fast_relax.apply(pose)

    log(f"pose.dump_pdb({output_pdb})...")
    pose.dump_pdb(output_pdb)

    log("OK -- relax finished")
    return 0


if __name__ == "__main__":
    sys.exit(main())
