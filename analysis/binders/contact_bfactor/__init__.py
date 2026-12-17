"""Contact frequency with the binder written as B-factor on chain A (MHC) of a representative.

  --grouping gene        one PDB per MHC gene, on the TM-score representative of the gene
  --grouping supergroup  one PDB per (supergroup HLA-I/CD1/MIC/... x binder_class, TCR pairs merged)
  --grouping both        both (default)

Output: results/contact_bfactor/{gene,supergroup}/. The PDBs of the gene mode feed
`run.py electrostatics` and the ChimeraX panels (binders/chimerax/)."""


def add_arguments(p):
    p.add_argument("--grouping", choices=["gene", "supergroup", "both"], default="both",
                   help="group the structures per MHC gene, per supergroup x binder class, or both")


def main(args):
    if args.grouping in ("gene", "both"):
        from . import gene
        gene.run()
    if args.grouping in ("supergroup", "both"):
        from . import supergroup
        supergroup.main()
