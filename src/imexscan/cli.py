"""Command-line interface for IMEXscan."""

import argparse
import shutil
import sys

from . import __version__
from . import annotation as annotation_mod
from . import pipeline


def _require_executable(executable, hint):
    if shutil.which(executable) is None:
        sys.exit(f"ERROR: '{executable}' not found. Activate the environment that "
                 f"provides it (e.g. conda activate imexscan) or {hint}.")


def main(argv=None):
    parser = argparse.ArgumentParser(
        prog="imexscan",
        description="IMEXscan: mining non-tailed prophages (Inovirus + DJR) and their "
                    "pHVR regions from bacterial genomes")
    parser.add_argument("-v", "--version", action="version",
                        version=f"%(prog)s {__version__}")
    sub = parser.add_subparsers(dest="command", required=True,
                                metavar="{run,install-db}")

    p_run = sub.add_parser("run", help="run the full mining pipeline on a directory of genomes")
    p_run.add_argument("-i", "--input", required=True, metavar="DIR",
                       help="directory with genome FASTA files (.fa/.fasta/.fna, optionally .gz)")
    p_run.add_argument("-o", "--output", required=True, metavar="DIR",
                       help="output directory")
    p_run.add_argument("--prefix", default="imexscan", metavar="STR",
                       help="prefix for result tables (default: imexscan)")
    p_run.add_argument("-t", "--threads", type=int, default=4,
                       help="number of genomes processed in parallel (default: 4)")
    p_run.add_argument("--hmm", metavar="DIR", action="append", default=None,
                       help="marker HMM directory (repeatable; default: bundled "
                            "Vibrio inovirus + DJR HMMs)")
    p_run.add_argument("--min-hallmark", type=int, default=4,
                       help="minimum hallmark signals per prophage (default: 4)")
    p_run.add_argument("--include-int", action="store_true",
                       help="also report int-type DJR prophages (own integrase, "
                            "not IMEX; off by default)")
    p_run.add_argument("--evalue", default="1e-5", metavar="FLOAT",
                       help="hmmsearch E-value cutoff (default: 1e-5)")
    p_run.add_argument("--skip-dif", action="store_true",
                       help="skip the dif-like att motif scan (boundaries then "
                            "default to core +/- 5 kb, quality becomes 'incomplete')")
    p_run.add_argument("--prodigal", default="prodigal", metavar="PATH",
                       help="prodigal executable (default: prodigal from PATH)")
    p_run.add_argument("--hmmsearch", default="hmmsearch", metavar="PATH",
                       help="hmmsearch executable (default: hmmsearch from PATH)")
    p_run.add_argument("--db-dir", default=annotation_mod.DEFAULT_DB_DIR, metavar="DIR",
                       help="pHVR annotation DB directory (default: ~/.cache/imexscan/db)")
    p_run.add_argument("--diamond", default="diamond", metavar="PATH",
                       help="diamond executable for pHVR annotation "
                            "(default: diamond from PATH)")
    p_run.add_argument("--skip-pHVR-annotation", action="store_true",
                       help="skip pHVR annotation (VFDB/CARD/DefenseFinder)")
    p_run.set_defaults(func=_cmd_run)

    p_db = sub.add_parser("install-db",
                          help="download and build pHVR annotation DBs "
                               "(VFDB / CARD / DefenseFinder)")
    p_db.add_argument("--db-dir", default=annotation_mod.DEFAULT_DB_DIR, metavar="DIR",
                      help="DB directory (default: ~/.cache/imexscan/db)")
    p_db.add_argument("--diamond", default="diamond", metavar="PATH",
                      help="diamond executable (default: diamond from PATH)")
    p_db.add_argument("--hmmsearch", default="hmmsearch", metavar="PATH",
                      help="hmmsearch executable (default: hmmsearch from PATH)")
    p_db.add_argument("--hmmpress", default="hmmpress", metavar="PATH",
                      help="hmmpress executable (default: hmmpress from PATH)")
    p_db.set_defaults(func=_cmd_install_db)

    args = parser.parse_args(argv)
    args.func(args)


def _cmd_run(args):
    _require_executable(args.prodigal, "pass --prodigal PATH")
    _require_executable(args.hmmsearch, "pass --hmmsearch PATH")
    pipeline.run(input_dir=args.input, out_dir=args.output, threads=args.threads,
                 hmm_dirs=args.hmm, min_hallmark=args.min_hallmark, evalue=args.evalue,
                 skip_dif=args.skip_dif, include_int=args.include_int,
                 prodigal=args.prodigal, hmmsearch=args.hmmsearch,
                 prefix=args.prefix,
                 db_dir=args.db_dir, diamond=args.diamond,
                 skip_phvr_annotation=args.skip_pHVR_annotation)


def _cmd_install_db(args):
    _require_executable(args.diamond, "pass --diamond PATH")
    _require_executable(args.hmmsearch, "pass --hmmsearch PATH")
    _require_executable(args.hmmpress, "pass --hmmpress PATH")
    annotation_mod.install_db(args.db_dir, diamond=args.diamond,
                              hmmsearch=args.hmmsearch, hmmpress=args.hmmpress)
