#!/bin/bash
#set -e

# NOVO: paths configuráveis via env var (com o default original do cluster como fallback),
# em vez de hardcoded -- torna o script portável entre máquinas/usuários.
ROSETTA_SIF="${ROSETTA_SIF:-/shared/groups/proteindesign/singularity_containers/rosetta-3.14-r371-mpi-tflow.sif}"
ROSETTA_DB="${ROSETTA_DB:-/home/gabriel.jara/Programas/rosetta.source.release-371/main/database}"
ROSETTA="singularity exec ${ROSETTA_SIF}"

PDBID=$1

$ROSETTA /opt/rosetta.source.release-371/main/tools/remodel/getBluePrintFromCoords.pl -pdbfile input_files/${PDBID}_A.pdb -chain A > input_files/${PDBID}_A.remodel

python scripts/patch_remodel.py  alignment.fasta input_files/${PDBID}_A.remodel input_files/${PDBID}_A_mod.remodel input_files/${PDBID}_refine_loop.loops 1

cat > flag_missing_loops<<EOF
-database ${ROSETTA_DB}
-in:file:s input_files/${PDBID}_A.pdb
-remodel:blueprint input_files/${PDBID}_A_mod.remodel

-run:chain A
-remodel:num_trajectory 50
-remodel:quick_and_dirty
-save_top 5
-in:ignore_unrecognized_res
-ignore_zero_occupancy false

-out:path:all output_files
-out:file:scorefile ${PDBID}_A.sc
-overwrite 
EOF

$ROSETTA remodel.mpitensorflow.linuxgccrelease @flag_missing_loops

cp 1.pdb input_files/${PDBID}_refine_loop.pdb

cat >  flag_recommended_NGK <<EOF
-database ${ROSETTA_DB}
-in:file:s input_files/${PDBID}_refine_loop.pdb
-in:file:fullatom
-loops:loop_file input_files/${PDBID}_refine_loop.loops
-loops:refine refine_kic 
-loops:fix_natsc true 
-loops:neighbor_dist 0.0 
-ex1 
-ex2
-out:pdb 
-out:file:fullatom 
-nstruct 1 #can be more
-overwrite 
EOF


$ROSETTA loopmodel.mpitensorflow.linuxgccrelease  @flag_recommended_NGK
