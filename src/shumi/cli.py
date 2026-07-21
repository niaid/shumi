"""
Command-line interface for shumi.
"""
from datetime import datetime
import sys

from .util.shumi_logging import setup_logging, log_run_context, prepare_dict_summary, generate_seed
from . import __version__
import logging
import argparse


def get_version():
    return __version__


# Subcommand handlers:
# Entry points for each CLI subcommand:
# - full
# - populate
# - umi
# - pcr
# - pbcss
# - ont


def cli_full(args: argparse.Namespace) -> None:
    """
    Entry point for [shumi full].
    """
    import logging
    from .config import load_config
    from .pipeline import run_pipeline

    logger = logging.getLogger(__name__)
    logger.debug("Running shumi full with CLI args: %s", prepare_dict_summary(args.__dict__))

    config = args.config
    cfg = load_config(config, cli_args=args)

    if 'seed' not in cfg['global'] or cfg['global']['seed'] is None:
        cfg['global']['seed'] = generate_seed(digits=6)

    if 'run_id' not in cfg['global'] or cfg['global']['run_id'] is None:
        cfg['global']['run_id'] = f"shumi_full_{cfg['global']['seed']}"

    run_pipeline(cfg)


def cli_populate(args: argparse.Namespace) -> None:
    """
    Entry point for [shumi populate].
    """
    import logging
    from . import populate as populate_mod

    logger = logging.getLogger(__name__)

    logger.debug("Validating shumi populate arguments: %s", args)

    args = populate_mod.infer_defaults(args)
    args = populate_mod.validate_args(args)

    logger.info("Running shumi populate with args: %s", args)

    populate_mod.run_populate(args)


def cli_umi(args: argparse.Namespace) -> None:
    """
    Entry point for [shumi umi] synthesis modes.
    """
    import logging
    from . import rtsssumi as rt_mod

    logger = logging.getLogger(__name__)

    logger.debug("Validating shumi umi arguments: %s", args)

    args = rt_mod.infer_defaults(args)
    args = rt_mod.validate_args(args)

    logger.info("Running shumi umi with args: %s", args)

    rt_mod.run_synthesis(args)


def cli_pcr(args: argparse.Namespace) -> None:
    """
    Entry point for [shumi pcr].
    """
    from . import pcr as pcr_mod

    logger = logging.getLogger(__name__)

    logger.debug("Validating shumi pcr arguments: %s", args)

    args = pcr_mod.infer_defaults(args)
    args = pcr_mod.validate_args(args)

    logger.info("Running shumi pcr with args: %s", args)

    pcr_mod.run_pcr(args)


def cli_pbccs(args: argparse.Namespace) -> None:
    """
    Entry point for [shumi pbccs].
    """
    from . import pbccs as pbccs_mod

    logger = logging.getLogger(__name__)

    logger.debug("Validating shumi pbccs arguments: %s", args)

    args = pbccs_mod.infer_defaults(args)
    args = pbccs_mod.validate_args(args)

    logger.info("Running shumi pbccs with args: %s", args)

    pbccs_mod.run_pbccs(args)


def cli_ont(args: argparse.Namespace) -> None:
    """
    Entry point for [shumi pbccs].
    """
    from . import ont as ont_mod

    logger = logging.getLogger(__name__)

    logger.debug("Validating shumi pbccs arguments: %s", args)

    args = ont_mod.infer_defaults(args)
    args = ont_mod.validate_args(args)

    logger.info("Running shumi ont with args: %s", args)

    ont_mod.run_ont(args)


def cli_genericseq(args: argparse.Namespace) -> None:
    """
    Entry point for [shumi genericseq].
    """
    from . import genericseq as generic_mod

    logger = logging.getLogger(__name__)

    logger.debug("Validating shumi genericseq arguments: %s", args)

    args = generic_mod.infer_defaults(args)
    args = generic_mod.validate_args(args)

    logger.info("Running shumi genericseq with args: %s", args)

    generic_mod.run_generic(args)


# --- Argument parser construction --------------------------------------------

def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="shumi",
        description="shUMI: simulation of high-throughput, UMI-based single-molecule "
                    "amplification and sequencing datasets.")

    # Global --version (works as: shumi --version)
    parser.add_argument("--version", "-V",
                        action="version",
                        default=None,
                        help="Show version and exit",
                        version=f"%(prog)s {get_version()}")

    # Parent parser with logging options, to be reused by subcommands
    general_args_parent = argparse.ArgumentParser(add_help=False)
    # Optional: also allow `shumi <subcmd> --version`
    general_args_parent.add_argument("--version", "-V",
                                     action="version",
                                     default=None,
                                     help="Show version and exit",
                                     version=f"%(prog)s {get_version()}")
    general_args_parent.add_argument("--seed",
                                     default=None,
                                     type=int,
                                     help="Seed value for random number generator (default: None)")
    general_args_parent.add_argument("--threads",
                                     metavar='t',
                                     default=1,
                                     type=int,
                                     help="Maximum number of threads (default: 1)")
    general_args_parent.add_argument("--out-dir",
                                     default="shumi_out/",
                                     metavar="path",
                                     type=str,
                                     help="Output directory (default: shumi_out)")
    general_args_parent.add_argument("--run-id",
                                     default=None,
                                     metavar="str",
                                     help="Run ID used to name output files (default: None)")
    general_args_parent.add_argument("--log-level",
                                     metavar="level",
                                     default="INFO",
                                     choices=["DEBUG", "INFO", "WARNING", "ERROR", "CRITICAL"],
                                     help="Logging verbosity (default: INFO)")

    # ===========================================
    # Define subcommands
    # ===========================================
    subparsers = parser.add_subparsers(
        dest="command",
        title="subcommands",
        required=True,
        metavar="{full,populate,umi,pcr,pbccs,ont,genericseq}")

    # ===========================================
    # [shumi full] Full pipeline argument parsing
    # # ===========================================
    full_p = subparsers.add_parser("full",
                                   help="Run a full simulation via a config file.",
                                   parents=[general_args_parent])
    full_p.add_argument("--config",
                        metavar="config",
                        required=True,
                        help="Path for configuration file.")
    full_p.set_defaults(func=cli_full)

    # ===========================================
    # [shumi populate] argument parsing
    # ===========================================
    pop_p = subparsers.add_parser("populate",
                                  description="Generate or load a reference input molecule population.",
                                  parents=[general_args_parent])
    pop_p.add_argument("--output",
                       required=False,
                       help="Output file for the input molecule population sequences (.fasta[.gz])")
    pop_p.add_argument("--output-abundances",
                       required=False,
                       help="Output file for the input molecule population abundances (.tsv)")
    pop_p.add_argument("--input-seq",
                       metavar="path",
                       type=str,
                       required=False,
                       help="Input file path to base sequence for simulation (single reference)")
    pop_p.add_argument("--input-pop",
                       metavar="path",
                       type=str,
                       required=False,
                       help="Input file path to a reference population for simulation")
    pop_p.add_argument("--random",
                       metavar="L",
                       type=int,
                       required=False,
                       help="Use random sequence of length L to simulate input molecule population base sequence")
    pop_p.add_argument("--dirichlet",
                       metavar="alpha",
                       type=float,
                       required=False,
                       help="Use Dirichlet model of haplotype frequencies in input molecule population")
    pop_p.add_argument("--dirichlet-mutation-rate",
                       metavar="m",
                       type=float,
                       default=1e-4,
                       required=False,
                       help="Mutation rate to use in dirichlet model of populated input molecule population")
    pop_p.add_argument("--nhaps",
                       metavar="h",
                       type=int,
                       required=False,
                       help="Number of haplotypes considered in Dirichlet population model")
    pop_p.add_argument("--clonal",
                       action="store_true",
                       required=False,
                       help="Use clonal input molecule population (single haplotype)")
    pop_p.set_defaults(func=cli_populate)

    # ===========================================
    # [shumi umi] one-UMI and two-UMI synthesis argument parsing
    # ===========================================
    def formatter(prog):
        # Using custom formatter to give more space to argument names.
        return argparse.HelpFormatter(prog, max_help_position=52)

    umi_p = subparsers.add_parser("umi",
                                  description="Attach one or two UMI tags to input molecule sequences, "
                                              "optionally modelling copying or extension errors.",
                                  parents=[general_args_parent],
                                  formatter_class=formatter)
    umi_p.add_argument("--mode",
                       metavar="mode",
                       default="umi",
                       choices=["umi", "2umi"],
                       help="Synthesis mode: umi attaches one UMI tag; "
                            "2umi attaches a first and second UMI tag "
                            "(default: umi)")

    # Inputs
    umi_p.add_argument("--input-molecules",
                      type=str,
                      metavar="path",
                      required=True,
                      help="Input molecule sequences for UMI tagging")
    umi_p.add_argument("--abundances",
                      type=str,
                      metavar="path",
                      required=False,
                      help="Input molecule abundances in TSV format (molecule name, abundance)")
    umi_p.add_argument("--umi-tag",
                      type=str,
                      metavar="primer",
                      required=True,
                      help="First UMI tag or primer schema; supports IUPAC symbols, grouped "
                           "homopolymers like (N)3 or (R)2, and optional UMI blocks in [...]")
    umi_p.add_argument("--umi-whitelist",
                      type=str,
                      metavar="path",
                      required=False,
                      help="File with one first-stage UMI per line to sample from")
    umi_p.add_argument("--fp",
                      type=str,
                      metavar="primer",
                      default='',
                      required=False,
                      help="Forward primer or adapter sequence for post-tag amplicon")
    umi_p.add_argument("--second-umi-tag",
                      type=str,
                      metavar="primer",
                      required=False,
                      help="Second UMI tag or primer schema to use for 2umi mode; supports "
                           "IUPAC symbols, grouped homopolymers like (N)3 or (R)2, and optional UMI blocks in [...]")
    umi_p.add_argument("--second-umi-whitelist",
                      type=str,
                      metavar="path",
                      required=False,
                      help="File with one second-stage UMI per line to sample from in 2umi mode")
    umi_p.add_argument("--n-templates",
                      type=int,
                      metavar="n",
                      required=True,
                      help="Number of UMI-tagged templates to generate from input molecules")
    umi_p.add_argument("--output-templates",
                      type=str,
                      metavar="path",
                      required=False,
                      help="Output path for generated templates")

    # First UMI-tagging error model
    umi_p.add_argument("--tag-error-rate",
                      type=float,
                      default=1e-4,
                      help="Per-base substitution error rate")
    umi_p.add_argument("--tag-mutation-kappa",
                      type=float,
                      default=2.0,
                      help="Transition/transversion ratio")
    umi_p.add_argument("--tag-mutation-matrix",
                      metavar="path",
                      type=str,
                      default=None,
                      help="Input matrix for first-tag mutation rates (.json)")
    umi_p.add_argument("--tag-recomb-rate",
                      type=float,
                      default=1e-3,
                      help="Per-molecule recombination probability per cycle.")

    # First UMI-tagging deletion model
    umi_p.add_argument("--tag-del-rate",
                      type=float,
                      default=6e-6,
                      help="Per-base deletion initiation rate.")
    umi_p.add_argument("--tag-del-a", type=float, default=0.08, help="Deletion BetaBinomial(n,a,b) shape a")
    umi_p.add_argument("--tag-del-b", type=float, default=11.30, help="Deletion BetaBinomial(n,a,b) shape b")
    umi_p.add_argument("--tag-del-max-len", type=int, default=500,
                      help="Deletion BetaBinomial(n,a,b) max length n")

    # First UMI-tagging insertion model
    umi_p.add_argument("--tag-ins-rate",
                      type=float,
                      default=7.5e-6,
                      help="Per-base insertion initiation rate.")
    umi_p.add_argument("--tag-ins-a", type=float, default=0.08, help="Insertion BetaBinomial(n,a,b) shape a")
    umi_p.add_argument("--tag-ins-b", type=float, default=583.86, help="Insertion BetaBinomial(n,a,b) shape b")
    umi_p.add_argument("--tag-ins-max-len", type=int, default=500,
                      help="Insertion BetaBinomial(n,a,b) max length n")

    # Second UMI-tagging error model
    umi_p.add_argument("--ss-tag-error-rate",
                      type=float,
                      default=2.5e-5,
                      help="Per-base substitution error rate")
    umi_p.add_argument("--ss-tag-mutation-kappa",
                      type=float,
                      default=2.0,
                      help="Transition/transversion ratio")
    umi_p.add_argument("--ss-tag-mutation-matrix",
                      metavar="path",
                      type=str,
                      default=None,
                      help="Input matrix for ss-tag mutation rates (JSON)")
    umi_p.add_argument("--ss-tag-recomb-rate",
                      type=float,
                      default=1e-3,
                      help="Per-molecule recombination probability per cycle.")

    # Second UMI-tagging deletion length model
    umi_p.add_argument("--ss-tag-del-rate",
                      type=float,
                      default=1e-6,
                      help="Per-base deletion initiation rate.")
    umi_p.add_argument("--ss-tag-del-a", type=float, default=0.21, help="Deletion BetaBinomial(n,a,b) shape a")
    umi_p.add_argument("--ss-tag-del-b", type=float, default=33.32, help="Deletion BetaBinomial(n,a,b) shape b")
    umi_p.add_argument("--ss-tag-del-max-len", type=int, default=500,
                      help="Deletion BetaBinomial(n,a,b) max length n")

    # Second UMI-tagging insertion model
    umi_p.add_argument("--ss-tag-ins-rate",
                      type=float,
                      default=1e-6,
                      help="Per-base insertion initiation rate.")
    umi_p.add_argument("--ss-tag-ins-a", type=float, default=10.24, help="Insertion BetaBinomial(n,a,b) shape a")
    umi_p.add_argument("--ss-tag-ins-b", type=float, default=17.36, help="Insertion BetaBinomial(n,a,b) shape b")
    umi_p.add_argument("--ss-tag-ins-max-len", type=int, default=500,
                      help="Insertion BetaBinomial(n,a,b) max length n")

    umi_p.set_defaults(func=cli_umi)

    # ===========================================
    # [shumi pcr] Simulated PCR argument parsing
    # ===========================================
    pcr_p = subparsers.add_parser("pcr",
                                  description="Simulation of PCR amplification on loaded DNA templates.",
                                  parents=[general_args_parent])
    pcr_p.add_argument("--input-templates",
                       required=True,
                       help="Input templates for PCR (.fasta[.gz]).")
    pcr_p.add_argument("--output-molecules",
                       required=False,
                       help="Output path for PCR products (.fasta[.gz]).")
    pcr_p.add_argument("--no-orientation-shuffle",
                       required=False,
                       action="store_true",
                       help="Do not shuffle the orientation of molecules from PCR product")
    pcr_p.add_argument("--cycles",
                       type=int,
                       default=30,
                       help="Number of PCR cycles.")
    pcr_p.add_argument("--sampled-molecules",
                       type=int,
                       default=None,
                       required=True,
                       help="Number of molecules to sample and save after PCR (default: None/inferred)")
    pcr_p.add_argument("--copy-prob",
                       type=float,
                       default=0.9,
                       help="Probability that a molecule is copied in a given cycle.")
    pcr_p.add_argument("--error-rate",
                       type=float,
                       default=2.5e-5,
                       help="Per-base substitution error rate")
    pcr_p.add_argument("--mutation-kappa",
                       type=float,
                       default=2.0,
                       help="Transition/transversion ratio")
    pcr_p.add_argument("--mutation-matrix",
                       metavar="path",
                       type=str,
                       default=None,
                       help="Input matrix for PCR mutation rates (JSON)")
    pcr_p.add_argument("--recomb-rate",
                       type=float,
                       default=1e-3,
                       help="Per-molecule recombination probability per cycle.")

    # Deletion length model
    pcr_p.add_argument("--del-rate",
                       type=float,
                       default=1e-6,
                       help="Per-base deletion initiation rate.")
    pcr_p.add_argument("--del-a", type=float, default=0.21, help="Deletion BetaBinomial(n,a,b) shape a/alpha")
    pcr_p.add_argument("--del-b", type=float, default=33.32, help="Deletion BetaBinomial(n,a,b) shape b/beta")
    pcr_p.add_argument("--del-max-len", type=int, default=500,
                       help="Deletion BetaBinomial(n,a,b) max length n")

    # Insertion model
    pcr_p.add_argument("--ins-rate",
                       type=float,
                       default=1e-6,
                       help="Per-base insertion initiation rate.")
    pcr_p.add_argument("--ins-a", type=float, default=0.24, help="Insertion BetaBinomial(n,a,b) shape a")
    pcr_p.add_argument("--ins-b", type=float, default=17.36, help="Insertion BetaBinomial(n,a,b) shape b")
    pcr_p.add_argument("--ins-max-len", type=int, default=500,
                       help="Insertion BetaBinomial(n,a,b) max length n")

    # Logistics/hyperparameters
    pcr_p.add_argument("--max-molecules",
                       type=int,
                       default=1_000_000,
                       help="Max molecules to track (downsample if exceeded).")
    pcr_p.add_argument("--chunk-size",
                       type=int,
                       default=2000,
                       help="Molecules per chunk for parallel processing.")
    pcr_p.set_defaults(func=cli_pcr)

    # ===========================================
    # [shumi pbccs] Simulated PacBio CCS sequencing argument parsing
    # ===========================================
    pbccs_p = subparsers.add_parser("pbccs",
                                    description="Run simulated PacBio CCS sequencing on DNA molecules.",
                                    parents=[general_args_parent])
    pbccs_p.add_argument("--input-molecules",
                         type=str,
                         metavar="path",
                         required=True,
                         help="Path to input DNA molecule sequences (.fasta[.gz])")
    pbccs_p.add_argument("--output-fastq",
                         type=str,
                         metavar="str",
                         help="Filename for final CCS reads (.fastq.gz)")
    pbccs_p.add_argument("--reads",
                         type=int,
                         metavar="r",
                         required=True,
                         help="Number of CCS reads to simulate")
    pbccs_p.add_argument("--movie-time",
                         type=float,
                         metavar="mt",
                         default=24.0,
                         help="Simulated sequencing movie time, in hours (default: 24)")
    pbccs_p.add_argument("--overhead",
                         type=float,
                         metavar="z",
                         default=1.5,
                         help="Proportion of extra distinct molecules to sample without replacement before "
                              "calling CCS (default: 1.5)")
    pbccs_p.add_argument("--sp1", metavar='p1', type=float, default=-0.00000102, required=False,
                         help=argparse.SUPPRESS)
    pbccs_p.add_argument("--sp2", metavar='p2', type=float, default=0.00004281, required=False,
                         help=argparse.SUPPRESS)
    pbccs_p.set_defaults(func=cli_pbccs)

    # ===========================================
    # [shumi ont] Simulated ONT sequencing argument parsing
    # ===========================================
    ont_p = subparsers.add_parser("ont",
                                  description="Run simulated ONT sequencing on DNA molecules.",
                                  parents=[general_args_parent])
    ont_p.add_argument("--input-molecules",
                       type=str,
                       metavar="path",
                       required=True,
                       help="Path to input DNA molecule sequences (.fasta[.gz])")
    ont_p.add_argument("--output-fastq",
                       type=str,
                       metavar="str",
                       help="Filename for final ONT reads (.fastq.gz)")
    ont_p.add_argument("--reads",
                       type=int,
                       metavar="r",
                       required=True,
                       help="Number of ONT reads to simulate")
    ont_p.add_argument("--model",
                       type=str,
                       metavar="model",
                       default="QSHMM-ONT-HQ.model",
                       help="Name/path of pbsim model to use for simulated ONT sequencing "
                            "(default: QSHMM-ONT-HQ.model)")
    ont_p.add_argument("--mean-accuracy",
                       type=float,
                       metavar="acc",
                       default=0.92,
                       help="Mean accuracy of simulated ONT reads (default: 0.92)")
    ont_p.set_defaults(func=cli_ont)

    # ===========================================
    # [shumi genericseq] Generic substitution-only sequencing
    # ===========================================
    genericseq_p = subparsers.add_parser("genericseq",
                                         description="Generic post-PCR sequencing with substitution-only errors.",
                                         parents=[general_args_parent])
    genericseq_p.add_argument("--input-molecules",
                              type=str,
                              metavar="path",
                              required=True,
                              help="Path to input DNA molecule sequences (.fasta[.gz])")
    genericseq_p.add_argument("--output-fastq",
                              type=str,
                              metavar="str",
                              help="Filename for final genericseq reads (.fastq[.gz])")
    genericseq_p.add_argument("--reads",
                              type=int,
                              metavar="r",
                              required=True,
                              help="Number of genericseq reads to simulate")
    genericseq_p.add_argument("--error-rate",
                              type=float,
                              default=1e-2,
                              metavar="e",
                              help="Per-base substitution error rate for genericseq sequencing")
    genericseq_p.add_argument("--mutation-kappa",
                              type=float,
                              default=2.0,
                              metavar="kappa",
                              help="Transition/transversion ratio for genericseq sequencing")
    genericseq_p.add_argument("--mutation-matrix",
                              type=str,
                              default=None,
                              metavar="path",
                              help="Path to mutation matrix file for arbitrary substitution biases")
    genericseq_p.set_defaults(func=cli_genericseq)

    return parser


def main(argv: list[str] | None = None) -> None:
    parser = build_parser()
    argv_tokens = sys.argv[1:] if argv is None else list(argv)
    args = parser.parse_args(argv_tokens)
    args._cli_tokens = argv_tokens

    # configure logging once per invocation
    level = getattr(logging, args.log_level.upper())
    timestamp = datetime.now().strftime("%Y%m%d-%H%M")
    log_name = f"shumi_{args.command}_{timestamp}"

    log_dir = args.out_dir

    log_file = setup_logging(
        log_dir=log_dir,
        log_name=log_name,
        level=level,
        to_stderr=True)

    logger = logging.getLogger(__name__)
    log_run_context(logger)
    logger.info("Starting shumi %s", args.command)

    if log_file:
        logger.info("Logging to file: %s", log_file)

    if not hasattr(args, "func"):
        logger.error("Unrecognized command: %s\n", args.command)
        parser.print_help()
        raise SystemExit(1)

    args.func(args)

    logger.info("Finished shumi %s", args.command)
