import argparse
from pathlib import Path

import numpy as np

from .io.fasta import read_fasta, write_fasta, replace_fasta_suffix
from .io.tabular import parse_abundances, write_mutations
from .models.strands import Strand
from .models.error_models import TranscriptionErrorModel
from .libs.seqlib import sample_primer, validate_primer_schema
from typing import List, Tuple, Dict, Any
import logging

from .util.shumi_logging import generate_seed

logger = logging.getLogger(__name__)


MODE_UMI = "umi"
MODE_2UMI = "2umi"


def load_umi_whitelist(path: str | Path, primer_schema: str) -> List[str]:
    """Load and validate one UMI per line for a primer schema.

    Blank lines and lines beginning with ``#`` are ignored.  For schemas with
    multiple separated variable UMI blocks, write their sequences joined by
    ``-``, matching the UMI identity reported by shUMI.
    """
    whitelist_path = Path(path)
    try:
        entries = [
            line.strip() for line in whitelist_path.read_text().splitlines()
            if line.strip() and not line.lstrip().startswith("#")
        ]
    except OSError as exc:
        raise ValueError(f"Unable to read UMI whitelist: {whitelist_path}") from exc

    if not entries:
        raise ValueError(f"UMI whitelist is empty: {whitelist_path}")

    for umi in entries:
        try:
            sample_primer(primer_schema, umi.split("-"))
        except ValueError as exc:
            raise ValueError(
                f"UMI {umi!r} in whitelist {whitelist_path} is incompatible "
                f"with primer schema {primer_schema!r}"
            ) from exc

    return entries


def infer_defaults(args: argparse.Namespace | Dict[str, Any]) -> Dict[str, Any]:
    if isinstance(args, argparse.Namespace):
        arg_dict: Dict[str, Any] = vars(args)
    else:
        arg_dict = args

    if arg_dict["seed"] is None:
        arg_dict["seed"] = generate_seed(digits=6)

    if arg_dict["run_id"] is None:
        arg_dict["run_id"] = f"shumi_umi_{arg_dict['seed']}"

    if arg_dict["output_templates"] is None:
        arg_dict["output_templates"] = str(Path(arg_dict["out_dir"]).joinpath(f"{arg_dict['run_id']}.fasta"))

    return arg_dict


def validate_args(args: argparse.Namespace | Dict[str, Any]) -> Dict[str, Any]:
    """
    Validate UMI synthesis command arguments.
    """
    if isinstance(args, argparse.Namespace):
        arg_dict: Dict[str, Any] = vars(args)
    else:
        arg_dict = args

    mode = arg_dict["mode"]

    if mode == MODE_UMI:
        if arg_dict["second_umi_tag"] is not None:
            raise ValueError("--second-umi-tag is only valid with --mode 2umi")
        if arg_dict.get("second_umi_whitelist") is not None:
            raise ValueError("--second-umi-whitelist is only valid with --mode 2umi")
    elif mode == MODE_2UMI:
        if arg_dict["fp"]:
            raise ValueError("--fp is only valid with --mode umi")
        if arg_dict["second_umi_tag"] is None:
            raise ValueError("--mode 2umi requires --second-umi-tag")
    else:
        raise ValueError(f"Unknown synthesis mode: {mode!r}. Expected 'umi' or '2umi'.")

    validate_primer_schema(arg_dict["umi_tag"])
    if arg_dict["second_umi_tag"] is not None:
        validate_primer_schema(arg_dict["second_umi_tag"])

    return arg_dict


def run_rt(input_seqs: str | Path | List[Strand],
           abundances: None | str | Path,
           n_templates: int,
           tag_error_model: TranscriptionErrorModel,
           umi_tag: str,
           umi_whitelist: List[str] | None = None,
           recombination_rate: float = 0.1,
           seed: int = 0) -> Tuple[List[Strand], Dict[str, List]]:
    if seed:
        np.random.seed(seed)

    # Load input molecule sequences
    if isinstance(input_seqs, str) or isinstance(input_seqs, Path):
        input_molecules = [Strand(name=record[0], sequence=record[1]) for record in read_fasta(input_seqs)]
    else:
        input_molecules = list(input_seqs)

    # Load molecule abundances
    if abundances is not None:

        # Abundances provided via TSV file
        molecule_abundances = parse_abundances(abundances)

        for molecule in input_molecules:
            if molecule.name not in molecule_abundances:
                raise ValueError(f"Missing abundance for input molecule: {molecule.name}")

        input_molecule_names = [molecule.name for molecule in input_molecules]
        for molecule in molecule_abundances:
            if molecule not in input_molecule_names:
                raise ValueError(f"Abundance file contains unknown molecule: {molecule}")
    else:
        # No abundances provided; assume equal proportions of each sequence
        molecule_abundances = {molecule.name: 1 / len(input_molecules) for molecule in input_molecules}

    cdnas = []
    abundance_arr = np.array([molecule_abundances[molecule.name] for molecule in input_molecules])

    # Simulate first UMI-tagging errors for each requested template

    # Data structure to track insertion positions and lengths,
    # so that we can resolve a proper alignment after including indels
    insertion_regions = dict()

    # Dictionary of mutations for transparency
    mutation_dict = dict()

    for i in range(n_templates):

        parent_molecule = np.random.choice(input_molecules, p=abundance_arr)

        donor_molecule = None
        recomb_bp = None

        # Simulate recombination first
        if np.random.rand() < recombination_rate:
            donor_molecule = np.random.choice(input_molecules, p=abundance_arr)
            recomb_bp = np.random.randint(len(parent_molecule.sequence))
            template_sequence = donor_molecule.sequence[:recomb_bp] + parent_molecule.sequence[recomb_bp:]
        else:
            template_sequence = parent_molecule.sequence

        # Simulate first UMI-tagging errors on parent/recombined sequence
        selected_umi = None if umi_whitelist is None else np.random.choice(umi_whitelist)
        if selected_umi is None:
            umi, cdna_seq, insertion_segments, mutations = tag_error_model.do_rt_umi(template_sequence, umi_tag)
        else:
            umi, cdna_seq, insertion_segments, mutations = tag_error_model.do_rt_umi(
                template_sequence, umi_tag, umi=selected_umi
            )

        # Resolve simulated insertions to global tracker
        for pos in insertion_segments:
            if pos in insertion_regions:
                insertion_regions[pos] = max([insertion_regions[pos], len(insertion_segments[pos])])
            else:
                insertion_regions[pos] = len(insertion_segments[pos])

        template_name = parent_molecule.name if donor_molecule is None else \
            f'{parent_molecule.name}+recomb_{recomb_bp}+{donor_molecule.name}'

        strand_name = f'template{i + 1}_{template_name}_umi={umi}'
        mutation_dict[strand_name] = mutations

        cdna_strand = Strand(name=strand_name, sequence=cdna_seq,
                             insertion_segments=insertion_segments)
        cdnas.append(cdna_strand)

    # Resolve insertions
    # # insertion_segment_length = dict
    # print(insertion_regions)
    aligned_cdnas = []
    true_lengths = []
    for cdna_strand in cdnas:
        aligned_cdna = Strand(name=cdna_strand.name,
                              sequence=cdna_strand.resolve_aligned_sequence(insertion_regions))
        true_lengths.append(aligned_cdna.get_length())
        aligned_cdnas.append(aligned_cdna)

    alignment_length = len(aligned_cdnas[0].sequence)
    assert all([len(aligned_cdna.sequence) == alignment_length for aligned_cdna in aligned_cdnas])

    logger.info(f'Post-UMI alignment length: {alignment_length}')
    logger.info(f'Post-UMI sequence length range (mean): '
                f'{min(true_lengths)} – {max(true_lengths)} ({np.mean(true_lengths)})')

    return aligned_cdnas, mutation_dict


def run_sss(input_seqs: str | Path | List[Strand],
            ss_tag_error_model: TranscriptionErrorModel,
            second_umi_tag: str,
            second_umi_whitelist: List[str] | None = None,
            recombination_rate: float = 0.1,
            seed: int = None):
    if isinstance(input_seqs, str) or isinstance(input_seqs, Path):
        input_cdna = [Strand(name=record[0], sequence=record[1]) for record in read_fasta(input_seqs)]
    else:
        input_cdna = input_seqs

    ssdnas = []

    # Data structure to track insertion positions and lengths,
    # so that we can resolve a proper alignment after including indels
    insertion_regions = dict()

    # Dictionary of mutations for transparency
    mutation_dict = dict()

    # No "sampling" of molecules: apply second UMI tag to all first-tag templates.
    for i, cdna_strand in enumerate(input_cdna):

        cdna_template_donor = None
        recomb_bp = None

        # Simulate recombination first
        if len(input_cdna) > 1 and np.random.rand() < recombination_rate:
            while cdna_template_donor is None or cdna_template_donor.name == cdna_strand.name:
                cdna_template_donor = np.random.choice(input_cdna)
            recomb_bp = np.random.randint(len(cdna_strand.sequence))
            template_sequence = cdna_strand.sequence[:recomb_bp] + cdna_template_donor.sequence[recomb_bp:]
        else:
            template_sequence = cdna_strand.sequence

        # Simulate second UMI-tagging errors on parent/recombined sequence
        selected_umi = None if second_umi_whitelist is None else np.random.choice(second_umi_whitelist)
        if selected_umi is None:
            umi, ssdna_seq, insertion_segments, mutations = ss_tag_error_model.do_sss_umi(template_sequence, second_umi_tag)
        else:
            umi, ssdna_seq, insertion_segments, mutations = ss_tag_error_model.do_sss_umi(
                template_sequence, second_umi_tag, umi=selected_umi
            )
        ss_tag_len = len(ssdna_seq) - len(template_sequence)
        insertion_segments = {
            pos + ss_tag_len: bases
            for pos, bases in insertion_segments.items()
        }

        for pos in insertion_segments:
            if pos in insertion_regions:
                insertion_regions[pos] = max([insertion_regions[pos], len(insertion_segments[pos])])
            else:
                insertion_regions[pos] = len(insertion_segments[pos])

        template_name = cdna_strand.name if cdna_template_donor is None else \
            f'{cdna_strand.name}+recomb_{recomb_bp}+{cdna_template_donor.name}'

        strand_name = f'template2umi{i + 1}_{template_name}_umi2={umi}'
        mutation_dict[strand_name] = mutations

        ssdna_strand = Strand(name=strand_name, sequence=ssdna_seq,
                              insertion_segments=insertion_segments)
        ssdnas.append(ssdna_strand)

    # Resolve insertions
    aligned_ssdnas = []
    true_lengths = []
    for ssdna_strand in ssdnas:
        aligned_ssdna = Strand(name=ssdna_strand.name,
                               sequence=ssdna_strand.resolve_aligned_sequence(insertion_regions))
        true_lengths.append(aligned_ssdna.get_length())
        aligned_ssdnas.append(aligned_ssdna)

    alignment_length = len(aligned_ssdnas[0].sequence)
    assert all([len(aligned_ssdna.sequence) == alignment_length for aligned_ssdna in aligned_ssdnas])

    logger.info(f'Post-2UMI alignment length: {alignment_length}')
    logger.info(f'Post-2UMI sequence length range (mean): '
                f'{min(true_lengths)} – {max(true_lengths)} ({np.mean(true_lengths)})')

    return aligned_ssdnas, mutation_dict


def run_synthesis(config):
    config = validate_args(config)

    input_molecules = config['input_molecules']
    abundances = config['abundances']
    mode = config['mode']
    n_templates = config['n_templates']
    output_templates = config['output_templates']
    seed = config['seed']

    if seed:
        np.random.seed(seed)

    logger.info("Initializing first UMI-tagging error model...")

    tag_deletion_params = (float(config['tag_del_rate']),
                           float(config['tag_del_a']),
                           float(config['tag_del_b']),
                           int(config['tag_del_max_len']))

    tag_insertion_params = (float(config['tag_ins_rate']),
                            float(config['tag_ins_a']),
                            float(config['tag_ins_b']),
                            int(config['tag_ins_max_len']))

    tag_model = TranscriptionErrorModel(substitution_rate=config['tag_error_rate'],
                                        substitution_kappa=config['tag_mutation_kappa'],
                                        substitution_matrix_fp=config['tag_mutation_matrix'],
                                        deletion_model=tag_deletion_params,
                                        insertion_model=tag_insertion_params)

    logger.info("Running first UMI tagging...")
    umi_whitelist = None
    if config.get('umi_whitelist') is not None:
        umi_whitelist = load_umi_whitelist(config['umi_whitelist'], config['umi_tag'])
        logger.info("Sampling first UMIs from %d whitelist entries", len(umi_whitelist))

    templates, mutations = run_rt(input_seqs=input_molecules,
                                  abundances=abundances,
                                  n_templates=n_templates,
                                  tag_error_model=tag_model,
                                  umi_tag=config['umi_tag'],
                                  umi_whitelist=umi_whitelist,
                                  recombination_rate=float(config['tag_recomb_rate']),
                                  seed=seed)

    logger.info("Finished first UMI tagging; saving output files...")
    write_fasta(replace_fasta_suffix(output_templates, '.umi.fasta'), templates)
    write_mutations(replace_fasta_suffix(output_templates, '.umi.mutations.tsv'), mutations)
    logger.info("...done")

    if config['fp']:
        templates = [Strand(name=templ.name, sequence=config['fp'] + templ.sequence)
                     for templ in templates]

    if mode == MODE_2UMI:
        logger.info("Initializing second UMI-tagging error model...")

        ss_tag_deletion_params = (float(config['ss_tag_del_rate']),
                                  float(config['ss_tag_del_a']),
                                  float(config['ss_tag_del_b']),
                                  int(config['ss_tag_del_max_len']))

        ss_tag_insertion_params = (float(config['ss_tag_ins_rate']),
                                   float(config['ss_tag_ins_a']),
                                   float(config['ss_tag_ins_b']),
                                   int(config['ss_tag_ins_max_len']))

        ss_tag_model = TranscriptionErrorModel(substitution_rate=config['ss_tag_error_rate'],
                                               substitution_kappa=config['ss_tag_mutation_kappa'],
                                               substitution_matrix_fp=config['ss_tag_mutation_matrix'],
                                               deletion_model=ss_tag_deletion_params,
                                               insertion_model=ss_tag_insertion_params)

        logger.info("Running second UMI tagging...")
        second_umi_whitelist = None
        if config.get('second_umi_whitelist') is not None:
            second_umi_whitelist = load_umi_whitelist(
                config['second_umi_whitelist'], config['second_umi_tag']
            )
            logger.info("Sampling second UMIs from %d whitelist entries", len(second_umi_whitelist))
        templates, mutations = run_sss(input_seqs=templates,
                                       ss_tag_error_model=ss_tag_model,
                                       second_umi_tag=config['second_umi_tag'],
                                       second_umi_whitelist=second_umi_whitelist,
                                       recombination_rate=float(config['ss_tag_recomb_rate']),
                                       seed=seed)

        logger.info("Finished second UMI tagging; saving output files...")
        write_fasta(replace_fasta_suffix(output_templates, '.2umi.fasta'), templates)
        write_mutations(replace_fasta_suffix(output_templates, '.2umi.mutations.tsv'), mutations)
        logger.info("...done")

    logger.info("Writing output templates: %s", output_templates)
    write_fasta(output_templates, templates)
    # sys.exit()
