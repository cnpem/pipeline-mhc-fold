"""Peptide x TCR in TCR:pMHC complexes: lengths and contacts per residue.

Population: that of `run.py contact-bfactor --grouping supergroup`, with
binder_class == "TCR". Output: results/peptide_tcr/.

  lengths   peptide_lengths.csv
  contacts  peptide_tcr_contacts.csv (1 row per peptide residue)
  all       the two steps (default)

The frequency panel plot (fig_peptide_tcr_contact_panel.*) previously
generated here is out of scope (visualization, not analysis) and was
removed; peptide_tcr_contact_frequency.csv is no longer generated."""


def add_arguments(p):
    p.add_argument("step", nargs="?", default="all", choices=["lengths", "contacts", "all"])


def main(args):
    from analysis.common.style import reset_rc
    from . import contacts, lengths
    steps = {"lengths": lengths.main, "contacts": contacts.main}
    for name in (["lengths", "contacts"] if args.step == "all" else [args.step]):
        reset_rc()
        steps[name]()
