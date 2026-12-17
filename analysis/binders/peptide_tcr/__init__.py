"""Peptide x TCR in TCR:pMHC complexes: lengths, contacts per residue and frequency panel per position.

Population: that of `run.py contact-bfactor --grouping supergroup`, with
binder_class == "TCR". Output: results/peptide_tcr/.

  lengths   peptide_lengths.csv
  contacts  peptide_tcr_contacts.csv (1 row per peptide residue)
  panel     fig_peptide_tcr_contact_panel{,_alpha_beta}.{png,pdf,svg} + peptide_tcr_contact_frequency.csv
  all       the three steps (default)"""


def add_arguments(p):
    p.add_argument("step", nargs="?", default="all", choices=["lengths", "contacts", "panel", "all"])


def main(args):
    from analysis.common.style import reset_rc
    from . import contacts, lengths, panel
    steps = {"lengths": lengths.main, "contacts": contacts.main, "panel": panel.main}
    for name in (["lengths", "contacts", "panel"] if args.step == "all" else [args.step]):
        reset_rc()
        steps[name]()
