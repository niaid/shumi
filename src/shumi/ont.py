"""
Oxford Nanopore (ONT) sequencing simulation module.
"""
import argparse
import logging
import subprocess
from pathlib import Path
from typing import List, Dict, Any

import numpy as np

from .io.fasta import read_fasta, get_fastq_read_names
from .models.strands import Strand
from .util.external import check_multiple_tools
from .util.external import find_executable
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
        arg_dict["run_id"] = f"shumi_ont_{arg_dict['seed']}"

    if arg_dict["output_fastq"] is None:
        arg_dict["output_fastq"] = str(Path(arg_dict["out_dir"]).joinpath(f"{arg_dict['run_id']}.ont.fastq.gz"))

    return arg_dict


def validate_args(args: argparse.Namespace | Dict[str, Any]) -> Dict[str, Any]:
    """
    Validate rtsssumi command arguments.
    """
    if isinstance(args, argparse.Namespace):
        arg_dict: Dict[str, Any] = vars(args)
    else:
        arg_dict = args

    return arg_dict


# --- Core simulation functions ---

def load_templates(input_path: str | Path) -> List[Strand]:
    """Load DNA template molecules from FASTA file."""
    return [Strand(name=rec[0], sequence=rec[1]) for rec in read_fasta(input_path)]


def extract_parent_template_from_molecule_name(mol_name: str) -> str:
    """
    Extract parent template ID from PCR molecule name.
    Expected format: mol_N_template=TEMPLATE_ID_copies=X_muts=Y
    """
    parts = mol_name.split('_template=')
    if len(parts) < 2:
        return mol_name

    template_part = parts[1].split('_copies=')[0]
    return template_part


def run_pbsim_ont(input_fasta: Path, output_prefix: Path, pbsim_model: Path,
                  accuracy: float, seed: int) -> None:
    """
    Run pbsim for ONT sequencing with quality score model.

    Args:
        input_fasta: Input FASTA file with templates
        output_prefix: Prefix for output files
        pbsim_model: Path to pbsim quality score model (e.g., QSHMM-ONT.model)
        accuracy: Mean accuracy (0-1, e.g., 0.95 for 95% accuracy)
        seed: Random seed
    """
    cmd = [
        'pbsim',
        '--seed', str(seed),
        '--strategy', 'templ',
        '--method', 'qshmm',
        '--qshmm', str(pbsim_model),
        '--accuracy-mean', str(accuracy),
        '--difference-ratio', "39:24:36",
        '--hp-del-bias', "6",
        '--template', str(input_fasta),
        '--prefix', str(output_prefix),
    ]

    with open(f'{output_prefix}.out', 'w') as fout, \
            open(f'{output_prefix}.err', 'w') as ferr:
        subprocess.run(cmd, stdout=fout, stderr=ferr, check=True)

    # Clean up intermediate files
    Path(f'{output_prefix}.maf.gz').unlink(missing_ok=True)


def process_ont_reads(run_dir: Path, run_id: str, templates: List[Strand],
                      output_fastq: Path) -> Dict[str, str]:
    """
    Process ONT reads: downsample and create read-to-template mapping.

    Args:
        run_dir: Directory with pbsim output
        run_id: Run identifier
        templates: Original molecule names for sequencing
        target_reads: Number of reads to sample
        seed: Random seed

    Returns:
        Dictionary mapping read IDs to template names
    """

    cmd_rename = [
        'mv', str(run_dir / f'{run_id}.fq.gz'), output_fastq
    ]
    subprocess.run(cmd_rename, check=True)

    read_ids = get_fastq_read_names(output_fastq)

    # Create read-to-molecule name mapping
    # pbsim ONT read ID format: S_{index} where index is 1-based
    mapping = {}
    for read_id in read_ids:
        idx = int(read_id.split('S_')[1]) - 1
        mapping[read_id] = templates[idx].name

    return mapping


def generate_read_fasta(output_fastq):
    """Convert to FASTA formats."""
    logger.info("Generating FASTA output...")

    output_fasta = output_fastq.replace('.fastq', '.fasta').replace('.fq', '.fasta')

    # FASTQ to FASTA
    cmd_fa = [
        'seqkit', 'fq2fa',
        '-o', output_fasta,
        output_fastq
    ]
    subprocess.run(cmd_fa, check=True)


# --- Main orchestration ---

def run_ont(args) -> Dict:
    """
    Run ONT sequencing simulation.

    Returns:
        Dictionary with summary statistics
    """

    input_templates = args['input_molecules']
    output_dir = args['out_dir']
    run_id = args['run_id']
    output_fastq = args['output_fastq']
    reads = args['reads']
    accuracy = args['mean_accuracy']
    model = args['model']
    seed = args['seed']

    # Check dependencies
    required_tools = {
        'pbsim': True,
        'samtools': True,
        'seqkit': True,
    }

    _ = check_multiple_tools(required_tools)

    # Get pbsim model
    pbsim_path = find_executable('pbsim')
    pbsim_model = pbsim_path.parent.parent / 'data' / model

    if not pbsim_model.exists():
        # Try alternative locations
        alt_paths = [
            pbsim_path.parent.parent / 'share' / 'pbsim' / model,
            pbsim_path.parent.parent / 'share' / 'pbsim3' / model,
            Path('/usr/share/pbsim') / model,
            Path('/usr/local/share/pbsim') / model,
            Path(model)
        ]
        for alt in alt_paths:
            if alt.exists():
                pbsim_model = alt
                break
        else:
            raise FileNotFoundError(f"Could not locate pbsim ONT model: {model}")

    logger.info(f"Using pbsim model: {pbsim_model}")

    run_dir = Path(output_dir).joinpath(f"{run_id}_ont")
    run_dir.mkdir(parents=True, exist_ok=True)

    # Load templates
    logger.info(f"Loading templates from {input_templates}...")
    templates = load_templates(input_templates)

    # Extract parent template IDs
    template_to_parent = {}
    for template in templates:
        parent_id = extract_parent_template_from_molecule_name(template.name)
        template_to_parent[template.name] = parent_id

    n_templates = len(templates)
    logger.info(f"Loaded {n_templates} templates")

    # Downsample molecules if needed
    # (this can happen if pbccs was called with overhead in a full run or the user manually provided
    # a sequence file or the user manually set a larger PCR molecule sampling)
    read_template_counts = {parent: 0 for parent in set(template_to_parent.values())}
    if len(templates) > reads:
        logger.info(f"Downsampling molecules before ONT sequencing: {n_templates} sequences -> {reads} reads")
        templates = np.random.choice(templates, size=reads, replace=False)

    for template in templates:
        read_template_counts[template_to_parent[template.name]] += 1

    # Write selected templates to temporary FASTA
    temp_fasta = run_dir / f'{run_id}.input_molecules.fasta'
    with open(temp_fasta, 'w') as f:
        for i, tmpl in enumerate(templates):
            f.write(f'>{tmpl.name}\n{tmpl.sequence}\n')

    # Run pbsim for ONT
    logger.info("Running pbsim for ONT sequencing...")
    output_prefix = run_dir / f'{run_id}'
    run_pbsim_ont(temp_fasta, output_prefix, pbsim_model, accuracy, seed)

    # Process reads and downsample
    read_mapping = process_ont_reads(run_dir, run_id, templates, output_fastq)

    # Write mapping file
    with open(run_dir / f'{run_id}_ont2molecule.txt', 'w') as f:
        for read_id in read_mapping.keys():
            f.write(f'{read_id}\t{read_mapping[read_id]}\n')

    # Convert to FASTQ/FASTA
    generate_read_fasta(output_fastq)

    # Clean up
    temp_fasta.unlink()

    # Return summary
    summary = {
        'templates_represented': len(set(template_to_parent.values())),
        'molecules_loaded': n_templates,
        'molecules_sequenced': reads,
        'templates_represented_seq': len([count for count in read_template_counts.values() if count > 0]),
        'reads_produced': len(read_mapping),
        'target_reads': reads,
        'read_template_counts': dict(read_template_counts),
    }

    min_reads = min(read_template_counts.values())
    max_reads = max(read_template_counts.values())
    mean_reads = np.mean(list(read_template_counts.values()))

    # logger.info(f"ONT simulation complete: {summary}")
    logger.info(f"ONT simulation complete:\n"
                f"\t{summary['templates_represented']} templates represented in PCR pool\n"
                f"\t{summary['molecules_loaded']} molecules loaded\n"
                f"\t{summary['molecules_sequenced']} molecules sequenced\n"
                f"\t{summary['templates_represented_seq']} templates represented in sequenced molecules\n"
                f"\t{summary['reads_produced']} reads produced\n"
                f"\t{summary['target_reads']} target reads\n"
                f"\tUMI family representation min-max (mean) reads: {min_reads}-{max_reads} ({mean_reads:.1f})")

    return summary
