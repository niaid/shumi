"""
Generic sequencing simulation module.
"""
import argparse
import logging
from collections import Counter
from math import log10
from pathlib import Path
from typing import Any, Dict, List

import numpy as np

from .io.fasta import open_maybe_gzip, read_fasta
from .models.error_models import (
    MatrixMutationModel,
    TransitionTransversionModel,
    UniformMutationModel,
)
from .models.strands import Strand
from .io.matrix import load_mutation_matrix, text_matrix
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
        arg_dict["run_id"] = f"shumi_genericseq_{arg_dict['seed']}"

    if arg_dict["output_fastq"] is None:
        arg_dict["output_fastq"] = str(Path(arg_dict["out_dir"]).joinpath(f"{arg_dict['run_id']}.fastq.gz"))

    return arg_dict


def validate_args(args: argparse.Namespace | Dict[str, Any]) -> Dict[str, Any]:
    if isinstance(args, argparse.Namespace):
        arg_dict: Dict[str, Any] = vars(args)
    else:
        arg_dict = args

    if arg_dict["reads"] <= 0:
        raise ValueError("--reads must be > 0")

    if not 0.0 <= arg_dict["error_rate"] < 1.0:
        raise ValueError("--error-rate must be >= 0.0 and < 1.0")

    if arg_dict["mutation_matrix"] is not None and arg_dict["mutation_kappa"] is None:
        return arg_dict

    if arg_dict["mutation_kappa"] is not None:
        if float(arg_dict["mutation_kappa"]) <= 0.0:
            raise ValueError("--mutation-kappa must be > 0.0")

    return arg_dict


def load_templates(input_path: str | Path) -> List[Strand]:
    return [Strand(name=rec[0], sequence=rec[1]) for rec in read_fasta(input_path)]


def extract_parent_template_from_molecule_name(mol_name: str) -> str:
    parts = mol_name.split("_template=")
    if len(parts) < 2:
        return mol_name

    return parts[1].split("_copies=")[0]


def _build_mutation_model(args: Dict[str, Any]):
    mutation_matrix = args["mutation_matrix"]
    mutation_kappa = args["mutation_kappa"]

    if mutation_matrix:
        matrix = load_mutation_matrix(mutation_matrix)
        logger.info("Using matrix model of sequencing mutations")
        logger.info("Sequencing mutation matrix: %s%s", mutation_matrix, text_matrix(matrix))
        return MatrixMutationModel(matrix=matrix)

    if mutation_kappa is not None and float(mutation_kappa) != 1.0:
        logger.info("Using kappa model of sequencing mutations")
        logger.info("Sequencing mutation kappa: %s", mutation_kappa)
        return TransitionTransversionModel(kappa=float(mutation_kappa))

    logger.info("Using uniform model of sequencing mutations")
    return UniformMutationModel()


def _phred_char_from_error_rate(error_rate: float) -> str:
    if error_rate <= 0.0:
        phred = 93
    else:
        phred = max(0, min(93, int(round(-10.0 * log10(error_rate)))))
    return chr(phred + 33)


def _mutate_sequence(sequence: str, error_rate: float, mutation_model) -> str:
    if error_rate <= 0.0:
        return sequence

    seq_chars = list(sequence)
    mut_count = np.random.binomial(n=len(seq_chars), p=error_rate)
    if mut_count == 0:
        return sequence

    mut_positions = np.random.choice(len(seq_chars), size=mut_count, replace=False)
    for position in mut_positions:
        original_base = seq_chars[int(position)]
        if original_base == "-":
            continue
        seq_chars[int(position)] = mutation_model.sample_mutation(original_base)

    return "".join(seq_chars)


def _get_fasta_path(output_fastq: str | Path) -> Path:
    output_fastq = str(output_fastq)
    output_fasta = output_fastq.replace(".fastq.gz", ".fasta.gz")
    output_fasta = output_fasta.replace(".fastq", ".fasta").replace(".fq", ".fasta")
    return Path(output_fasta)


def run_generic(args) -> Dict[str, Any]:
    input_templates = args["input_molecules"]
    output_dir = Path(args["out_dir"])
    run_id = args["run_id"]
    output_fastq = Path(args["output_fastq"])
    reads = int(args["reads"])
    error_rate = float(args["error_rate"])
    seed = int(args["seed"]) if args["seed"] is not None else None

    if seed is not None:
        np.random.seed(seed)

    run_dir = output_dir / f"{run_id}_genericseq"
    run_dir.mkdir(parents=True, exist_ok=True)

    logger.info("Loading templates from %s...", input_templates)
    templates = load_templates(input_templates)
    n_templates = len(templates)
    logger.info("Loaded %s templates", n_templates)

    mutation_model = _build_mutation_model(args)
    qv_char = _phred_char_from_error_rate(error_rate)

    template_to_parent = {
        template.name: extract_parent_template_from_molecule_name(template.name)
        for template in templates
    }

    n_reads = min(reads, n_templates)
    if n_reads < reads:
        logger.warning(
            "Requested %s reads but only %s PCR molecules are available; sequencing all available molecules.",
            reads,
            n_templates,
        )

    if n_reads == 0:
        raise ValueError("No input molecules were available for generic sequencing.")

    if n_templates > n_reads:
        selected = list(np.random.choice(templates, size=n_reads, replace=False))
    else:
        selected = list(templates)

    read_template_counts = Counter()
    fasta_path = _get_fasta_path(output_fastq)

    with open_maybe_gzip(output_fastq, "wt") as fastq_handle, open_maybe_gzip(fasta_path, "wt") as fasta_handle:
        for index, template in enumerate(selected, start=1):
            mutated_sequence = _mutate_sequence(template.sequence, error_rate, mutation_model)
            read_id = f"read_{index}"
            read_name = f"{read_id}_template={template.name}"

            fastq_handle.write(f"@{read_name}\n{mutated_sequence}\n+\n{qv_char * len(mutated_sequence)}\n")
            fasta_handle.write(f">{read_name}\n{mutated_sequence}\n")
            read_template_counts[template_to_parent[template.name]] += 1

    mapping_path = run_dir / f"{run_id}.genericseq2molecule.txt"
    with open(mapping_path, "w") as mapping_handle:
        for index, template in enumerate(selected, start=1):
            mapping_handle.write(f"read_{index}\t{template.name}\n")

    summary = {
        "templates_represented": len(set(template_to_parent.values())),
        "molecules_loaded": n_templates,
        "molecules_sequenced": len(selected),
        "templates_represented_seq": len([count for count in read_template_counts.values() if count > 0]),
        "reads_produced": len(selected),
        "target_reads": reads,
        "output_fastq": str(output_fastq),
        "output_fasta": str(fasta_path),
        "read_template_counts": dict(read_template_counts),
        "phred_char": qv_char,
    }

    min_reads = min(read_template_counts.values())
    max_reads = max(read_template_counts.values())
    mean_reads = np.mean(list(read_template_counts.values()))

    logger.info(
        "Generic sequencing complete:\n"
        "\t%s templates represented in PCR pool\n"
        "\t%s molecules loaded\n"
        "\t%s molecules sequenced\n"
        "\t%s templates represented in sequenced molecules\n"
        "\t%s reads produced\n"
        "\t%s target reads\n"
        "\tConstant QV character: %s\n"
        "\tUMI family representation min-max (mean) reads: %s-%s (%.1f)",
        summary["templates_represented"],
        summary["molecules_loaded"],
        summary["molecules_sequenced"],
        summary["templates_represented_seq"],
        summary["reads_produced"],
        summary["target_reads"],
        qv_char,
        min_reads,
        max_reads,
        mean_reads,
    )

    return summary
