"""ANDROMEDA command-line interface."""

import argparse
import sys

from . import __version__
from . import compile as compile_cmd
from . import function_by_taxa, mapping, relabd
from . import init as init_cmd
from .utils import AndromedaError, setup_logging

DESCRIPTION = """\
ANDROMEDA: profiling metagenomes against the ANDROMEDA oral microbiome gene catalog.

Typical workflow:
  ANDROMEDA init             -o DB --figshare <ID>                              (once)
  ANDROMEDA map              -r sample.fastq.gz --db DB -s sample -o outs/      (once per sample)
  ANDROMEDA compile          -i outs/ --db DB -o counts.h5ad
  ANDROMEDA relabd           -i counts.h5ad -f taxa    -o results/study
  ANDROMEDA relabd           -i counts.h5ad -f KEGG_ko -o results/study --raw-counts
  ANDROMEDA function_by_taxa -i counts.h5ad -f KEGG_ko -o results/study

Run `ANDROMEDA <command> -h` for the options of each command.
"""

COMMANDS = [
    ("init", [], init_cmd,
     "Download a database release and build its bowtie2 index.",
     init_cmd.__doc__),
    ("map", [], mapping,
     "Align single-end reads for one sample and count reads per gene.",
     mapping.__doc__),
    ("compile", [], compile_cmd,
     "Combine per-sample gene counts into one annotated .h5ad.",
     compile_cmd.__doc__),
    ("relabd", [], relabd,
     "Gene-length-corrected relative abundance of taxa or a functional feature.",
     relabd.__doc__),
    ("function_by_taxa", ["function-by-taxa"], function_by_taxa,
     "Length-corrected contribution of each taxon to each function, per sample.",
     function_by_taxa.__doc__),
]


def build_parser():
    parser = argparse.ArgumentParser(
        prog="ANDROMEDA", description=DESCRIPTION,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--version", action="version", version=f"ANDROMEDA {__version__}")
    common = argparse.ArgumentParser(add_help=False)
    g = common.add_argument_group("logging")
    g.add_argument("-v", "--verbose", action="store_true", help="Show debug messages.")
    g.add_argument("-q", "--quiet", action="store_true", help="Only show warnings and errors.")

    sub = parser.add_subparsers(dest="command", metavar="<command>")
    for name, aliases, module, help_, doc in COMMANDS:
        p = sub.add_parser(name, aliases=aliases, help=help_, description=doc, parents=[common],
                           formatter_class=argparse.RawDescriptionHelpFormatter)
        module.add_arguments(p)
        p.set_defaults(func=module.run)
    return parser


def main(argv=None):
    parser = build_parser()
    args = parser.parse_args(argv)
    if not getattr(args, "func", None):
        parser.print_help()
        return 1
    setup_logging(verbose=args.verbose, quiet=args.quiet)
    try:
        rc = args.func(args)
    except AndromedaError as e:
        print(f"ANDROMEDA {args.command}: error: {e}", file=sys.stderr)
        rc = 2
    except KeyboardInterrupt:
        print("Interrupted.", file=sys.stderr)
        rc = 130
    sys.exit(rc)


if __name__ == "__main__":
    main()
