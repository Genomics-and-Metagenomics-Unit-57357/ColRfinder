"""
colrfinder.cli
==============
Command-line entry point for ColRfinder.

Usage:
    colrfinder \\
        --input_dir          <directory with FASTA assemblies (*.fasta/*.fa/*.fna)> \\
        --organism            <organism name for the gene panel, e.g. Klebsiella_pneumoniae> \\
        --drug                <drug name to select exclusion list, e.g. COLISTIN or TIGECYCLINE> \\
        --assembly_type       short|long \\
        --output_dir          <output directory> \\
        [--amrfinder_organism <organism value for amrfinder -O flag, e.g. Klebsiella>] \\
        [--is_db              <path to ISfinder BLAST nucleotide db>]  (required if --assembly_type long) \\
        [--threads            <int, default 60>] \\
        [--list]              list available organisms and exit \\
        [--list_drugs]        list available drugs (exclusion lists) and exit \\
        [--cov_threshold      <float, default 0>]
"""

from __future__ import annotations

import argparse
import sys

from . import __version__
from .data import list_drugs, list_organisms
from .core import run_pipeline


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="ColRfinder",
        description="ColRfinder: AMR mutation analysis pipeline. Runs "
                     "AMRFinderPlus (and, for long-read assemblies, an "
                     "ISfinder BLAST) on a directory of FASTA assemblies, "
                     "then processes the results into per-sample and "
                     "cohort-level resistance reports.",
    )
    parser.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    parser.add_argument("--input_dir", default=None,
                         help="Directory containing assembly FASTA files "
                              "(*.fasta / *.fa / *.fna)")
    parser.add_argument("--organism", default=None,
                         help="Organism to analyse for the gene panel "
                              "(e.g. Klebsiella_pneumoniae, Acinetobacter_baumannii)")
    parser.add_argument("--drug", default=None,
                         help="Drug whose exclusion list to apply in Step 4 "
                              "(e.g. COLISTIN, TIGECYCLINE). "
                              "Use --list_drugs to see available options.")
    parser.add_argument("--assembly_type", default=None, choices=["short", "long"],
                         help="short (contig-break check) or long (ISfinder "
                              "BLAST check) assembly mode for the mgrB "
                              "upstream check")
    parser.add_argument("--output_dir", default=None,
                         help="Root output directory; per-sample subdirs and "
                              "an annotation/ subdir are created here")
    parser.add_argument("--amrfinder_organism", default=None,
                         help="Organism value passed to `amrfinder -O` "
                              "(e.g. Klebsiella, Escherichia). REQUIRED: "
                              "--mutation_all (used to generate *_MUT.txt) "
                              "only works with an organism specified.")
    parser.add_argument("--is_db", default=None,
                         help="Path to the ISfinder BLAST nucleotide database "
                              "(required when --assembly_type long)")
    parser.add_argument("--threads", type=int, default=60,
                         help="Threads for amrfinder / blastn (default: 60)")
    parser.add_argument("--list", action="store_true",
                         help="List available organisms and exit")
    parser.add_argument("--list_drugs", action="store_true",
                         help="List available drugs (exclusion lists) and exit")
    parser.add_argument("--cov_threshold", type=float, default=0.0,
                         help="Minimum %% coverage to keep a row (default: 0)")
    return parser


def main(argv: list[str] | None = None) -> None:
    parser = build_parser()
    args = parser.parse_args(argv)

    # Info-only modes (no other args required)
    if args.list:
        list_organisms()  # exits
    if args.list_drugs:
        list_drugs()  # exits

    # All processing modes require these args
    if not args.organism:
        sys.exit("[ERROR] --organism is required. Use --list to see available organisms.")
    if not args.drug:
        sys.exit("[ERROR] --drug is required. Use --list_drugs to see available options.")
    if not args.input_dir:
        sys.exit("[ERROR] --input_dir is required (directory of FASTA assemblies).")
    if not args.output_dir:
        sys.exit("[ERROR] --output_dir is required.")
    if not args.assembly_type:
        sys.exit("[ERROR] --assembly_type is required (short or long).")
    if args.assembly_type == "long" and not args.is_db:
        sys.exit("[ERROR] --is_db is required when --assembly_type long.")
    if not args.amrfinder_organism:
        sys.exit("[ERROR] --amrfinder_organism is required (needed for amrfinder's "
                  "-O and --mutation_all flags, e.g. Klebsiella, Escherichia).")

    run_pipeline(args)


if __name__ == "__main__":
    main()
