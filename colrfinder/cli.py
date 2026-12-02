"""
colrfinder.cli
==============
Command-line entry point.

Three ways to run:

  assemblies (full pipeline)
      ColRfinder --input_dir assemblies/ --output_dir out/ \\
                 --organism Klebsiella_pneumoniae --amrfinder_organism Klebsiella

  existing AMRFinderPlus output (no amrfinder, no BLAST)
      ColRfinder --annotation_dir annotation/ --output_dir out/ \\
                 --organism Klebsiella_pneumoniae

  existing AMRFinderPlus output + a previous locus check (identical to the
  second, but with the mgrB promoter features back)
      ColRfinder --annotation_dir annotation/ --output_dir out/ \\
                 --organism Klebsiella_pneumoniae \\
                 --locus_file all_samples_mgrB_locus_check.txt
"""

from __future__ import annotations

import argparse
import sys

from . import __version__
from .classify import PROMOTER_EVIDENCE_WINDOW
from .core import run_pipeline
from .data import list_organisms


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="ColRfinder",
        description="ColRfinder: colistin-resistance analysis pipeline. Runs "
                    "AMRFinderPlus on a directory of FASTA assemblies, checks the "
                    "mgrB promoter + gene locus by BLAST, and classifies each "
                    "sample with the embedded exclusion list and ColS list.",
    )
    parser.add_argument("--version", action="version", version=f"%(prog)s {__version__}")

    main = parser.add_argument_group("main options")
    main.add_argument("--input_dir",
                      help="Directory of assembly FASTA files (*.fasta/*.fa/*.fna). "
                           "Required unless --annotation_dir is given.")
    main.add_argument("--output_dir",
                      help="Root output directory")
    main.add_argument("--organism",
                      help="Organism for the colistin gene panel, exclusion list and "
                           "ColS list (e.g. Klebsiella_pneumoniae). See --list.")
    main.add_argument("--amrfinder_organism",
                      help="Organism passed to `amrfinder -O` (e.g. Klebsiella). "
                           "Required when AMRFinderPlus is run: --mutation_all "
                           "(which produces *_MUT.txt) only works with an organism.")

    reuse = parser.add_argument_group("reusing earlier output (skip AMRFinderPlus / BLAST)")
    reuse.add_argument("--annotation_dir",
                       help="Directory of existing <sample>_AMR.txt / <sample>_MUT.txt. "
                            "AMRFinderPlus is not run. Without --input_dir or "
                            "--locus_file the mgrB locus check is skipped.")
    reuse.add_argument("--locus_file",
                       help="A previous all_samples_mgrB_locus_check.txt. The locus "
                            "check is not re-run; its features are taken from this file.")

    optional = parser.add_argument_group("optional inputs (improve mgrB insertion reporting)")
    optional.add_argument("--is_db",
                          help="ISfinder BLAST nucleotide database prefix. Without it, "
                               "mgrB insertions are still detected but not named.")
    optional.add_argument("--gfa_dir",
                          help="Directory of assembly graphs named <sample>.gfa. Names "
                               "the IS in fragmented (short-read) assemblies. Segment "
                               "names must match the FASTA contig names.")

    tuning = parser.add_argument_group("tuning")
    tuning.add_argument("--exclusion_file",
                        help="File of features to exclude; REPLACES the embedded list. "
                             "Plain text (one per line, '#' comments allowed) or a "
                             ".tsv/.csv with an 'Element_symbol' header.")
    tuning.add_argument("--cols_list_file",
                        help="File of ColS-list entries; REPLACES the embedded list. "
                             "One per line; a line containing ' + ' is an AND-rule. "
                             "Takes build_cv_lists.py's cols_list.txt unchanged.")
    lists = parser.add_argument_group(
        "switching the lists off (both are ON by default)")
    lists.add_argument("--no_lists", action="store_true",
                       help="Run with neither list: every colistin feature that "
                            "could be a mechanism is called. Raw mechanism "
                            "detection -- high sensitivity, poor specificity.")
    lists.add_argument("--no_exclusion_list", action="store_true",
                       help="Keep the ColS list, drop the exclusion list: lineage "
                            "background is no longer removed.")
    lists.add_argument("--no_cols_list", action="store_true",
                       help="Keep the exclusion list, drop the ColS list: an mgrB "
                            "lesion is never cancelled by a broken PhoPQ.")

    tuning.add_argument("--promoter_window", type=int, default=PROMOTER_EVIDENCE_WINDOW,
                        help=f"bp upstream of the transcription start within which an "
                             f"mgrB promoter difference counts as evidence "
                             f"(default: {PROMOTER_EVIDENCE_WINDOW}; 0 = no window)")
    tuning.add_argument("--gate_promoter_lesion", action="store_true",
                        help="Also require a promoter insertion/truncation to fall "
                             "inside --promoter_window. Off by default, which is what "
                             "build_cv_lists.py does.")
    tuning.add_argument("--threads", type=int, default=60,
                        help="Threads for amrfinder (default: 60)")

    parser.add_argument("--list", action="store_true",
                        help="List available organisms and exit")
    parser.add_argument("--cov_threshold", type=float, help=argparse.SUPPRESS)
    parser.add_argument("--assembly_type", choices=["short", "long"], help=argparse.SUPPRESS)
    return parser


def main(argv: list[str] | None = None) -> None:
    parser = build_parser()
    args = parser.parse_args(argv)

    if args.list:
        list_organisms()

    missing = [flag for flag, value in (
        ("--organism", args.organism),
        ("--output_dir", args.output_dir),
    ) if not value]
    if not args.input_dir and not args.annotation_dir:
        missing.append("--input_dir or --annotation_dir")
    if args.input_dir and not args.amrfinder_organism and not args.annotation_dir:
        missing.append("--amrfinder_organism")
    if missing:
        parser.error(f"missing required argument(s): {', '.join(missing)} "
                     f"(use --list to see available organisms)")

    for flag, value in (("--assembly_type", args.assembly_type),
                        ("--cov_threshold", args.cov_threshold)):
        if value is not None:
            print(f"[WARNING] {flag} is deprecated and ignored.", file=sys.stderr)

    if args.no_lists:
        args.no_exclusion_list = args.no_cols_list = True
    for flag, off, given in (("--exclusion_file", args.no_exclusion_list, args.exclusion_file),
                             ("--cols_list_file", args.no_cols_list, args.cols_list_file)):
        if off and given:
            parser.error(f"{flag} was given but its list is switched off")

    run_pipeline(args)


if __name__ == "__main__":
    main()
