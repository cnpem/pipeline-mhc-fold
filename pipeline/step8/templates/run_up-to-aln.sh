#!/bin/bash
#set -e

mkdir input_files
mkdir output_files

PDBID=$1
CHAIN=$2

cp ../1_filtered_structures/${PDBID}_mhc_complex.pdb .

pdb_tidy ${PDBID}_mhc_complex.pdb | pdb_selchain -A | grep -v '^END'> mhc.pdb
pdb_tidy ${PDBID}_mhc_complex.pdb | pdb_delchain -A | pdb_occ -0.0 > no_mhc.pdb

cat mhc.pdb no_mhc.pdb > input_files/${PDBID}_A.pdb

python scripts/make_aln.py input_files/${PDBID}_A.pdb  ${PDBID}.pdb alignment.fasta ${CHAIN} A

if wget --spider -q "https://files.rcsb.org/download/${PDBID}.pdb"; then
    wget -q "https://files.rcsb.org/download/${PDBID}.pdb"
    python scripts/make_aln.py input_files/${PDBID}_A.pdb  ${PDBID}.pdb alignment.fasta ${CHAIN} A

elif wget --spider -q "https://files.rcsb.org/download/${PDBID}.cif"; then
    wget -q "https://files.rcsb.org/download/${PDBID}.cif"
    python scripts/make_aln.py input_files/${PDBID}_A.pdb  ${PDBID}.cif alignment.fasta ${CHAIN} A

else
    echo "Estrutura ${PDBID} não encontrada"
fi

