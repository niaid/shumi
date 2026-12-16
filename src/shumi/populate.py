from __future__ import annotations

import argparse
import logging
import numpy as np
import csv
from typing import List, Dict, Optional, Any, Tuple
from pathlib import Path
from collections import Counter

from .io.fasta import write_population_fasta, read_input_dna_fasta, replace_fasta_suffix
from .models.population import ClonalPopulation, RandomDirichletPopulation, Population, HaplotypeMutation
from .libs.seqlib import BASES
from .util.shumi_logging import generate_seed

logger = logging.getLogger(__name__)


def infer_defaults(args: argparse.Namespace | Dict[str, Any]) -> Dict[str, Any]:
    if isinstance(args, argparse.Namespace):
        arg_dict: Dict[str, Any] = vars(args)
    else:
        arg_dict = args

    if arg_dict["seed"] is None:
        arg_dict["seed"] = generate_seed(digits=6)

    if arg_dict["run_id"] is None:
        arg_dict["run_id"] = f"shumi_populate_{arg_dict['seed']}"

    if arg_dict["out_dir"] is None:
        arg_dict["out_dir"] = f"shumi_out_{arg_dict['seed']}/"

    return arg_dict


def validate_args(args: argparse.Namespace | Dict[str, Any]) -> Dict[str, Any]:
    """
    Validate populate command arguments.

    Valid combinations:
    1. --random L --clonal
    2. --random L --dirichlet alpha --nhaps h
    3. --input-seq path --clonal
    4. --input-seq path --dirichlet alpha --nhaps h
    5. --input-pop path
    """
    if isinstance(args, argparse.Namespace):
        arg_dict: Dict[str, Any] = vars(args)
    else:
        arg_dict = args

    # Must specify exactly one input source
    input_sources = [arg_dict.get("input_seq"), arg_dict.get("random"), arg_dict.get("input_pop")]
    n_sources = sum(x is not None for x in input_sources)

    if n_sources == 0:
        raise ValueError(
            "populate requires one input source:\n"
            "  --random L          (generate random sequence of length L)\n"
            "  --input-seq path    (use sequence from FASTA file)\n"
            "  --input-pop path    (use population from FASTA alignment)"
        )

    if n_sources > 1:
        raise ValueError("--input-seq, --random, and --input-pop are mutually exclusive.")

    # If using --random or --input-seq, must specify population model
    if arg_dict.get("input_pop") is None:
        has_clonal = arg_dict.get("clonal", False)
        has_dirichlet = arg_dict.get("dirichlet") is not None

        if not has_clonal and not has_dirichlet:
            raise ValueError(
                "When using --random or --input-seq, must specify population model:\n"
                "  --clonal                    (single haplotype)\n"
                "  --dirichlet alpha --nhaps h (Dirichlet distributed haplotypes)"
            )

        if has_clonal and has_dirichlet:
            raise ValueError("--clonal and --dirichlet are mutually exclusive.")

        if has_dirichlet and arg_dict.get("nhaps") is None:
            raise ValueError("--dirichlet requires --nhaps (number of haplotypes).")

        if arg_dict["input_seq"] is not None:
            extentions_allowed = ['.fasta', '.fa', '.fasta.gz', '.fa.gz']
            if not any([arg_dict["input_seq"].endswith(ext) for ext in extentions_allowed]):
                raise ValueError("--input-seq must refer to a FASTA[.gz] file")

    # If using --input-pop, shouldn't specify population model
    else:

        extentions_allowed = ['.fasta', '.fa', '.fasta.gz', '.fa.gz']
        if not any([arg_dict["input_pop"].endswith(ext) for ext in extentions_allowed]):
            raise ValueError("--input-pop must refer to a FASTA[.gz] file")

        if arg_dict.get("clonal") or arg_dict.get("dirichlet") is not None:
            logger.warning(
                "--input-pop ignores --clonal and --dirichlet flags. "
                "Population structure is determined from input file."
            )

    if arg_dict["output"] is None:
        arg_dict["output"] = str(Path(arg_dict["out_dir"]).joinpath(f"{arg_dict['run_id']}.rna.fasta"))

    return arg_dict


def generate_clonal_population(base_seq: str) -> ClonalPopulation:
    """
    Generate a clonal population (single haplotype at 100% abundance).
    """
    population = ClonalPopulation(
        base_seq=base_seq,
        haplotypes=[base_seq],
        abundances=np.array([1.0])
    )

    logger.info(f"Generated clonal population with sequence length {len(base_seq)}")
    return population


def generate_random_dirichlet_population(base_seq: str,
                                         nhaps: int,
                                         alpha: float,
                                         per_base_mutation_rate: float = 1e-2,
                                         seed: Optional[int] = None) -> RandomDirichletPopulation:
    """
    Generate a set of haplotypes derived from a base sequence according to a Dirichlet distribution.
    """

    if nhaps < 1:
        raise ValueError("nhaps must be >= 1")

    rng = np.random.default_rng(seed)
    length = len(base_seq)

    # Generate Dirichlet haplotype frequencies
    alpha_vec = np.full(shape=(nhaps,), fill_value=alpha, dtype=float)
    abundances = rng.dirichlet(alpha_vec)
    abundances.sort()  # Sort for consistent ordering

    # Generate haplotypes
    haplotypes: List[str] = [base_seq]  # hap[0] is base
    mutations: List[HaplotypeMutation] = []

    # Convert base to numpy array for efficient mutation
    base_arr = np.array(list(base_seq), dtype="U1")

    # Precompute alternative bases for each base (exclude self)
    alt_bases_map: Dict[str, np.ndarray] = {
        b: np.array([x for x in BASES if x != b], dtype="U1") for b in BASES
    }

    for hap_index in range(1, nhaps):
        # Copy the base sequence
        hap_arr = base_arr.copy()

        # Sample number of mutations from binomial distribution
        n_mut = rng.binomial(n=length, p=per_base_mutation_rate)

        # Ensure at least one mutation for derived haplotypes
        if n_mut == 0 and length > 0:
            n_mut = 1

        if n_mut > 0:
            # Sample unique positions to mutate
            positions = rng.choice(length, size=min(n_mut, length), replace=False)
            for pos in positions:
                ref_base = hap_arr[pos]
                # Choose an alternative base different from reference
                alt_candidates = alt_bases_map[ref_base]
                alt_base = rng.choice(alt_candidates)
                hap_arr[pos] = alt_base

                mutations.append(
                    HaplotypeMutation(
                        hap_index=hap_index,
                        position=int(pos),
                        ref_base=str(ref_base),
                        alt_base=str(alt_base),
                    )
                )

        haplotypes.append("".join(hap_arr.tolist()))

    population = RandomDirichletPopulation(
        base_seq=base_seq,
        haplotypes=haplotypes,
        abundances=abundances,
        mutations=mutations
    )

    logger.info(
        f"Generated Dirichlet population: {nhaps} haplotypes, "
        f"length={length}, alpha={alpha}, {len(mutations)} total mutations"
    )

    return population


def parse_size_annotation(header: str) -> Optional[float]:
    """
    Parse 'size=N' annotation from FASTA header.

    Supports formats:
    - >seq1;size=100
    - >seq1 size=100
    - >seq1;size=100;other_annotations

    Parameters
    ----------
    header : str
        FASTA header (without '>')

    Returns
    -------
    size : float or None
        The size value if found, otherwise None
    """
    import re

    # Match size=N where N is an integer or float
    # Handle both ';' and ' ' as delimiters
    match = re.search(r'size=(\d+\.?\d*)', header, re.IGNORECASE)
    if match:
        return float(match.group(1))

    return None


def load_population_from_fasta(fasta_path: str | Path) -> Tuple[List[str], np.ndarray]:
    """
    Load a population from a FASTA file (possibly aligned).

    Abundances are computed in one of two ways:
    1. From 'size=N' annotations in sequence headers (if present)
    2. By counting duplicate sequences (if no size annotations)

    Parameters
    ----------
    fasta_path : str or Path
        Path to FASTA file containing population sequences.

        Two formats supported:
        - Duplicate sequences: each sequence appears multiple times
        - Deduplicated with size annotations: >seq1;size=100

    Returns
    -------
    haplotypes : List[str]
        Unique sequences in the population.
    abundances : np.ndarray
        Relative abundances (frequencies) of each haplotype.
        Sum to 1.0.
    """
    logger.debug(f"Loading population from {fasta_path}")

    # Read all sequences with headers
    records = read_input_dna_fasta(fasta_path, allow_gaps=True)

    if len(records) == 0:
        logger.error(f"No sequences found in {fasta_path}")
        raise ValueError(f"No sequences found in {fasta_path}")

    # Check if any headers have size annotations
    has_size_annotations = any(parse_size_annotation(record[0]) is not None
                               for record in records)

    if has_size_annotations:
        # Mode 1: Use size annotations
        logger.info("Detected 'size=' annotations in headers, using for abundances")

        seq_to_size: Dict[str, float] = {}

        for header, sequence in records:
            size = parse_size_annotation(header)

            if size is None:
                logger.debug(f"Sequence '{header}' missing size annotation, assuming size=1")
                size = 1.0

            # If sequence appears multiple times, sum the sizes
            if sequence in seq_to_size:
                logger.warning(f"Duplicate sequence found (headers: '{header}'). "
                               f"Summing size annotations.")
                seq_to_size[sequence] += size
            else:
                seq_to_size[sequence] = size

        # Extract unique haplotypes and sizes
        haplotypes = list(seq_to_size.keys())
        sizes = np.array([seq_to_size[seq] for seq in haplotypes], dtype=float)

        # Normalize to abundances
        abundances = sizes / sizes.sum()

        logger.info(
            f"Loaded population from size annotations: "
            f"{len(records)} input sequences, {len(haplotypes)} unique haplotypes, "
            f"total size={sizes.sum():.0f}"
        )

    else:
        # Mode 2: Count duplicate sequences
        logger.info("No size annotations detected, counting duplicate sequences")

        sequences = [record[1] for record in records]
        seq_counts = Counter(sequences)

        # Extract unique haplotypes and their counts
        haplotypes = list(seq_counts.keys())
        counts = np.array([seq_counts[seq] for seq in haplotypes], dtype=float)

        # Compute relative abundances
        abundances = counts / counts.sum()

        logger.info(f"Loaded population: {len(sequences)} total sequences, "
                    f"{len(haplotypes)} unique haplotypes")

    # Sort by abundance (descending) for consistency
    sorted_indices = np.argsort(-abundances)
    haplotypes = [haplotypes[i] for i in sorted_indices]
    abundances = abundances[sorted_indices]

    logger.info(f"Abundance range: {abundances.min():.6f} - {abundances.max():.6f}")

    return haplotypes, abundances


def detect_mutations_from_alignment(haplotypes: List[str]) -> List[HaplotypeMutation]:
    """
    Detect mutations in haplotypes relative to the most abundant (first) haplotype.

    Assumes haplotypes are aligned sequences of equal length.

    Parameters
    ----------
    haplotypes : List[str]
        Aligned haplotype sequences. haplotypes[0] is treated as reference.

    Returns
    -------
    mutations : List[HaplotypeMutation]
        All mutations relative to reference haplotype.
    """

    if len(haplotypes) == 0:
        return []

    ref_seq = haplotypes[0]
    mutations: List[HaplotypeMutation] = []

    for hap_index in range(1, len(haplotypes)):
        hap_seq = haplotypes[hap_index]

        if len(hap_seq) != len(ref_seq):
            raise ValueError(f"Haplotype {hap_index} length ({len(hap_seq)}) differs from "
                             f"reference length ({len(ref_seq)}). Sequences must be aligned.")

        # Find all positions that differ from reference
        for pos in range(len(ref_seq)):
            ref_base = ref_seq[pos]
            alt_base = hap_seq[pos]

            if ref_base != alt_base:
                mutations.append(HaplotypeMutation(hap_index=hap_index,
                                                   position=pos,
                                                   ref_base=ref_base,
                                                   alt_base=alt_base))

    logger.info(f"Detected {len(mutations)} mutations across {len(haplotypes) - 1} derived haplotypes")
    return mutations


def write_population_mutations_tsv(mutations: List[HaplotypeMutation],
                                   tsv_path: str | Path) -> None:
    """
    Write haplotype mutations to a TSV file.

    Columns:
        hap_index   (int)
        position    (0-based int)
        ref_base    (single char)
        alt_base    (single char)
    """
    tsv_path = Path(tsv_path)

    with open(tsv_path, "w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, delimiter="\t")
        writer.writerow(["hap_index", "position", "ref_base", "alt_base"])

        for m in mutations:
            writer.writerow([m.hap_index, m.position, m.ref_base, m.alt_base])

    logger.debug(f"Wrote {len(mutations)} mutations to {tsv_path}")


def write_population_abundances_tsv(haplotypes: List[str],
                                    abundances: np.ndarray,
                                    tsv_path: str | Path) -> None:
    """
    Write haplotype abundances to a TSV file.

    Columns:
        hap_index   (int)
        abundance   (float, 0-1)
        length      (int, ungapped length)
    """
    tsv_path = Path(tsv_path)

    with open(tsv_path, "w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, delimiter="\t")
        writer.writerow(["hap_index", "abundance", "length"])

        for hap_index, (hap_seq, abundance) in enumerate(zip(haplotypes, abundances)):
            ungapped_len = len(hap_seq.replace('-', ''))
            writer.writerow([f'RNA{hap_index + 1}', f"{abundance:.8f}", ungapped_len])

    logger.debug(f"Wrote abundances for {len(haplotypes)} haplotypes to {tsv_path}")


def run_populate(cfg: Dict[str, Any]) -> Population:
    """
    Main entry point for populate command.

    Handles three modes:
    1. Clonal population
    2. Dirichlet-distributed population
    3. Load population from FASTA
    """

    # Determine base sequence
    if cfg.get('input_pop'):
        # Mode 3: Load population from FASTA
        logger.info(f"Loading population from input FASTA file: {cfg['input_pop']}")
        haplotypes, abundances = load_population_from_fasta(cfg['input_pop'])

        mutations = []  # Ignore mutation tabulation when pop is provided

        # Create population object
        population = Population(
            haplotypes=haplotypes,
            abundances=abundances
        )

    else:
        # Determine base sequence from --random or --input-seq
        if cfg.get('random'):
            logger.info(f"Generating random sequence of length {cfg['random']}")
            base_seq_array = np.random.choice(list(BASES), size=cfg['random'])
            base_seq = "".join(base_seq_array.tolist())

        else:  # input_seq
            logger.info(f"Loading base sequence from {cfg['input_seq']}")
            input_seqs = read_input_dna_fasta(cfg['input_seq'], allow_gaps=False)
            if len(input_seqs) == 0:
                raise ValueError(f"No sequences found in {cfg['input_seq']}")
            if len(input_seqs) > 1:
                raise ValueError(
                    f"Multiple sequences in {cfg['input_seq']}, "
                    f"but --input-seq requires a single sequence file. "
                    f"Use --input-pop for population files."
                )
            base_seq = input_seqs[0][1]

        # Generate population based on model
        if cfg.get('clonal'):
            # Mode 1: Clonal population
            logger.info("Using a clonal population model")
            population = generate_clonal_population(base_seq)
            mutations = []

        else:
            # Mode 2: Dirichlet population
            logger.info(f"Generating Dirichlet population with alpha={cfg['dirichlet']}")
            population = generate_random_dirichlet_population(base_seq=base_seq,
                                                              nhaps=cfg['nhaps'],
                                                              alpha=cfg['dirichlet'],
                                                              per_base_mutation_rate=cfg['dirichlet_mutation_rate'],
                                                              seed=cfg['seed'])

            mutations = population.mutations if hasattr(population, 'mutations') else []

    # Write outputs
    logger.info("Writing population outputs")

    # Write FASTA
    output_path = cfg['output']
    logger.debug(f"Writing population FASTA: {output_path}")
    write_population_fasta(population, output_path)

    # Write abundances
    abundances_path = cfg['output_abundances']
    if not abundances_path:
        abundances_path = replace_fasta_suffix(output_path, '.abundances.tsv')

    logger.debug(f"Writing abundances TSV: {abundances_path}")
    write_population_abundances_tsv(
        population.haplotypes,
        population.abundances,
        abundances_path
    )

    # Write mutations (if any)
    if mutations:
        mutations_path = replace_fasta_suffix(output_path, '.mutations.tsv')
        logger.debug(f"Writing mutations TSV: {mutations_path}")
        write_population_mutations_tsv(mutations, mutations_path)
    else:
        logger.debug("Skipping mutation table writing (either the user provided population or clonal population used)")

    logger.info("Population generation completed")

    return population
