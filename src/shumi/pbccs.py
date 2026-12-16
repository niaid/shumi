"""
PacBio CCS sequencing simulation module.
"""
import argparse
import functools
import logging
import multiprocessing
import os
import subprocess
from pathlib import Path
from typing import List, Dict, Tuple, Any

import numpy as np
import pysam
from scipy.stats import nbinom
from tqdm import tqdm
from collections import Counter

from .io.fasta import read_fasta, write_fasta
from .models.strands import Strand
from .util.external import check_pbccs_dependencies, get_pbsim_data_model
from . import visualizations as viz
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
        arg_dict["run_id"] = f"shumi_pbccs_{arg_dict['seed']}"

    if arg_dict["output_fastq"] is None:
        arg_dict["output_fastq"] = str(Path(arg_dict["out_dir"]).joinpath(f"{arg_dict['run_id']}.fastq.gz"))

    return arg_dict


def validate_args(args: argparse.Namespace | Dict[str, Any]) -> Dict[str, Any]:
    """
    Validate rtsssumi command arguments.
    """
    if isinstance(args, argparse.Namespace):
        arg_dict: Dict[str, Any] = vars(args)
    else:
        arg_dict = args

    if arg_dict['overhead'] < 1.0:
        raise ValueError("--overhead must be >= 1.0")

    if arg_dict['movie_time'] < 10:
        raise ValueError("--movie-time must be >= 10")

    if arg_dict['reads'] <= 0:
        raise ValueError("--reads must be > 0")

    return arg_dict

# Functions for sampling number of polymerase passes, as a function of molecule length & movie time

def clipped_nb(p: float) -> np.ndarray:
    """Compute PMF for clipped negative binomial with support [3, 60]."""
    pmf = np.array([nbinom._pmf(i, 2, p) for i in range(61)])
    pmf[0] = pmf[1] = pmf[2] = 0.0
    pmf[60] += nbinom._sf(61, 2, p)
    return pmf / pmf.sum()


def get_nbin_p(read_length: int, movie_time: int, sp1: float, sp2: float) -> float:
    """Calculate negative binomial p parameter based on read length and movie time."""
    slope = sp1 * movie_time + sp2
    return slope * read_length


def sample_num_passes(read_length: int, movie_time: int, sp1: float, sp2: float) -> int:
    """Sample number of sequencing passes for a molecule."""
    p = get_nbin_p(read_length, movie_time, sp1, sp2)
    dist = clipped_nb(p)
    return np.random.choice(np.arange(61), p=dist)


# --- Core simulation functions ---

def load_templates(input_path: str | Path) -> List[Strand]:
    """Load DNA template molecules from FASTA file."""
    return [Strand(name=rec[0], sequence=rec[1]) for rec in read_fasta(input_path)]


def calculate_molecules_needed(target_reads: int, overhead: float) -> int:
    """Calculate number of distinct molecules to sequence given target and overhead."""
    return int(target_reads * overhead)


def sample_molecule_passes(templates: List[Strand], movie_time: int,
                           sp1: float, sp2: float, seed: int = None) -> Dict[str, int]:
    """Assign number of sequencing passes to each template molecule."""
    if seed is not None:
        rng = np.random.default_rng(seed)

    passes_dict = {}
    for template in templates:
        n_passes = sample_num_passes(len(template.sequence), movie_time, sp1, sp2)
        passes_dict[template.name] = n_passes

    return passes_dict


def write_molecules_by_passes(templates: List[Strand], passes_dict: Dict[str, int],
                              output_dir: Path, run_id: str):
    """Split molecules into separate FASTA files by number of passes."""
    output_dir.mkdir(parents=True, exist_ok=True)

    pass_counts = set(passes_dict.values())
    for n_passes in pass_counts:
        molecules = [t for t in templates if passes_dict[t.name] == n_passes]

        # Create new Strand objects with modified names (don't modify originals)
        molecules_with_passes = [
            Strand(name=f'{mol.name}_{n_passes}-passes', sequence=mol.sequence)
            for mol in molecules
        ]

        out_file = output_dir / f'{run_id}.{n_passes}-passes.fasta'
        write_fasta(out_file, molecules_with_passes)


def run_pbsim_batch(n_passes: int, output_dir: Path, run_id: str,
                    pbsim_model: Path, seed: int) -> None:
    """Run pbsim for a single pass-count batch."""
    input_fasta = output_dir / f'{run_id}.{n_passes}-passes.fasta'

    cmd = [
        'pbsim',
        '--seed', str(seed),
        '--strategy', 'templ',
        '--method', 'errhmm',
        '--errhmm', str(pbsim_model),
        '--template', str(input_fasta),
        '--pass-num', str(n_passes),
        '--difference-ratio', '22:45:33',
        '--prefix', str(output_dir / f'{run_id}.{n_passes}-passes'),
        '--id-prefix', f'{run_id}.{n_passes}',
    ]

    with open(output_dir / f'{run_id}.{n_passes}-passes.out', 'w') as fout, \
            open(output_dir / f'{run_id}.{n_passes}-passes.err', 'w') as ferr:
        subprocess.run(cmd, stdout=fout, stderr=ferr, check=True)

    # Clean up intermediate files (MAF if generated)
    (output_dir / f'{run_id}.{n_passes}-passes.maf').unlink(missing_ok=True)


def merge_and_sort_subreads(output_dir: Path, run_dir: Path, run_id: str):
    """Merge all subread BAM files and sort by name."""
    logger.info("Merging subread BAM files...")

    merged_bam = run_dir / f'{run_id}.subreads-merged.bam'
    sorted_bam = run_dir / f'{run_id}.subreads.bam'

    cmd_merge = [
        'samtools', 'merge', '-r', '-f',
        str(merged_bam),
        str(output_dir / '*.bam')
    ]
    subprocess.run(' '.join(cmd_merge), shell=True, check=True)

    cmd_sort = [
        'samtools', 'sort', '-n',
        '-o', str(sorted_bam),
        str(merged_bam)
    ]
    subprocess.run(cmd_sort, check=True)

    merged_bam.unlink()


def run_ccs_tool(run_dir: Path, run_id: str, threads: int):
    """Run PacBio ccs tool to generate consensus sequences."""
    logger.info("Generating CCS reads...")

    input_bam = run_dir / f'{run_id}.subreads.bam'
    output_bam = run_dir / f'{run_id}.ccs_prelim.bam'

    cmd = [
        'ccs',
        '--num-threads', str(threads),
        '--log-level', 'INFO',
        str(input_bam),
        str(output_bam)
    ]

    with open(run_dir / f'{run_id}.ccs.out', 'w') as fout:
        subprocess.run(cmd, stdout=fout, stderr=fout, check=True)


def downsample_ccs_reads(run_dir: Path, run_id: str, target_reads: int,
                         temp_dir: Path, seed: int = None) -> Tuple[List[str], Dict[str, str], int]:
    """Sample target number of CCS reads from full set."""

    if seed is not None:
        np.random.seed(seed)

    logger.info("Downsampling CCS reads...")

    bam = pysam.AlignmentFile(run_dir / f'{run_id}.ccs_prelim.bam',
                              mode='rb', check_sq=False)

    ccs_ids = list(sorted([read.query_name for read in bam]))
    bam.close()

    n_produced = len(ccs_ids)

    if target_reads > n_produced:
        raise ValueError(
            f"Insufficient CCS reads: requested {target_reads}, produced {n_produced}. "
            f"Increase --overhead parameter."
        )

    sampled_ids = np.random.choice(ccs_ids, size=target_reads, replace=False)

    # Write sampled IDs to file
    with open(run_dir / f'{run_id}.ccs_sampled.txt', 'w') as f:
        f.write('\n'.join(sampled_ids))

    # Extract sampled reads to new BAM
    cmd = [
        'samtools', 'view', '-b',
        '-N', str(run_dir / f'{run_id}.ccs_sampled.txt'),
        str(run_dir / f'{run_id}.ccs_prelim.bam')
    ]

    with open(run_dir / f'{run_id}.ccs.bam', 'wb') as fout:
        subprocess.run(cmd, stdout=fout, check=True)

    # Create CCS -> molecule mapping
    mapping = create_ccs_template_mapping(sampled_ids, temp_dir, run_id)

    return list(sampled_ids), mapping, n_produced


def create_ccs_template_mapping(ccs_ids: List[str], temp_dir: Path, run_id: str) -> Dict[str, str]:
    """
    Map CCS read IDs back to original molecule names.

    CCS ID format: {run_id}.{n_passes}/{index}/ccs
    Index refers to the position in the FASTA file for that pass count.
    """
    mapping = {}

    # Build a cache of molecule names for each pass count
    pass_to_molecules = {}

    for ccs_id in ccs_ids:
        # Parse CCS ID: "shumi_3944_pbccs.10/105/ccs"
        parts = ccs_id.split('/')
        if len(parts) < 2:
            mapping[ccs_id] = ccs_id
            continue

        # Extract pass count and index
        prefix = parts[0]  # e.g., "shumi_3944_pbccs.10"
        n_passes = int(prefix.split('.')[-1])  # e.g., 10
        index = int(parts[1])  # e.g., 105 (1-based from pbsim)

        # Load molecule names for this pass count if not cached
        if n_passes not in pass_to_molecules:
            fasta_file = temp_dir / f'{run_id}.{n_passes}-passes.fasta'
            if fasta_file.exists():
                molecules = []
                for record in read_fasta(fasta_file):
                    molecules.append(record[0])  # name only
                pass_to_molecules[n_passes] = molecules
            else:
                pass_to_molecules[n_passes] = []

        # Map index to molecule name (pbsim uses 1-based indexing)
        molecules = pass_to_molecules[n_passes]
        if 0 < index <= len(molecules):
            mol_name = molecules[index - 1]
            # Remove the "_N-passes" suffix that we added
            mol_name = '_'.join(mol_name.split('_')[:-1])
            mapping[ccs_id] = mol_name
        else:
            mapping[ccs_id] = ccs_id

    return mapping


def extract_parent_template_from_molecule_name(mol_name: str) -> str:
    """
    Extract parent template ID from PCR molecule name.
    Expected format: mol_N_template=TEMPLATE_ID_copies=X_muts=Y
    """
    parts = mol_name.split('_template=')
    if len(parts) < 2:
        return mol_name  # Fallback to full name

    template_part = parts[1].split('_copies=')[0]
    return template_part


def write_output_formats(run_dir: Path, run_id: str,
                         output_fastq: Path):
    """Convert BAM to FASTQ and FASTA formats."""
    logger.info("Writing output files...")

    # BAM to FASTQ
    cmd_fq = [
        'samtools', 'bam2fq',
        '-T', 'np,rq',
        '-0', output_fastq,
        str(run_dir / f'{run_id}.ccs.bam')
    ]
    subprocess.run(cmd_fq, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=True)

    output_fasta = str(output_fastq).replace('.fastq', '.fasta').replace('.fq', '.fasta')

    # FASTQ to FASTA
    cmd_fa = [
        'seqkit', 'fq2fa',
        '-o', output_fasta,
        output_fastq
    ]
    subprocess.run(cmd_fa, check=True)


def cleanup_intermediates(output_dir: Path):
    """Compress intermediate files."""
    logger.info("Compressing intermediate files...")

    cmd = [
        'tar', '-czf', f'{output_dir}.tar.gz',
        '-C', str(output_dir.parent),
        output_dir.name
    ]
    subprocess.run(cmd, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=True)

    cmd_rm = ['rm', '-r', str(output_dir)]
    subprocess.run(cmd_rm, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=True)


# --- Main orchestration ---

def run_pbccs(args) -> Dict:
    """
    Run PacBio CCS sequencing simulation.

    Args:
        input_templates: Path to template molecules (FASTA from rt umi/2umi)
        output_dir: Directory for output files
        reads: Number of CCS reads to generate
        movie_time: Sequencing movie time in hours
        overhead: Multiplier for distinct input molecules to sequence without replacement
            (accounts for CCS failures)
        sp1, sp2: Parameters for pass distribution model
        threads: Number of threads for parallel processing
        seed: Random seed for reproducibility

    Returns:
        Dictionary with summary statistics
    """
    from .util.external import check_tool

    logger.debug("shumi pbccs entry point")

    # input_templates: str | Path,
    input_templates = args['input_molecules']
    # output_dir: str | Path,
    output_dir = args['out_dir']
    output_fastq = args['output_fastq']
    run_id = args['run_id']
    # reads: int,
    reads = args['reads']
    # movie_time: int = 20,
    movie_time = args['movie_time']
    # overhead: float = 1.5,
    overhead = args['overhead']
    # sp1: float = -0.00000102,
    sp1 = args['sp1']
    # sp2: float = 0.00004281,
    sp2 = args['sp2']
    # threads: int = 1,
    threads = args['threads']
    # seed: int = None
    seed = args['seed']

    rng = np.random.default_rng(seed)

    # Check dependencies - but make ccs optional
    logger.info('Checking pbccs dependencies')
    ccs_available = False
    try:
        check_tool('ccs', required=True)
        logger.info('ccs found - will generate CCS reads')
        ccs_available = True
    except:
        logger.warning("ccs tool not found - will stop at subreads.bam")
        ccs_available = False

    # Check other required tools
    required_tools = {
        'pbsim': True,
        'samtools': True,
        'seqkit': ccs_available,  # Only required if we're making CCS
    }

    from .util.external import check_multiple_tools, get_pbsim_data_model
    tools = check_multiple_tools(required_tools)
    logger.info('pbsim, samtools, and seqkit found')
    pbsim_model = get_pbsim_data_model(tools['pbsim'])

    run_dir = Path(output_dir).joinpath(f'{run_id}_pbccs')
    run_dir.mkdir(parents=True, exist_ok=True)
    mapping_path = run_dir / f'{run_id}.ccs2molecule.txt'

    run_id = run_dir.name
    temp_dir = run_dir / f'{run_id}_tmp'

    # Load templates and calculate needed molecules
    logger.info(f"Loading templates from {input_templates}...")
    all_templates = load_templates(input_templates)

    # Extract parent template IDs from molecule names
    template_to_parent = {}
    for template in all_templates:
        parent_id = extract_parent_template_from_molecule_name(template.name)
        template_to_parent[template.name] = parent_id

    n_molecules = int(reads * overhead)
    logger.debug(f'Molecules loaded: {len(all_templates)}')
    logger.debug(f'Reads requested: {reads} || Overhead: {overhead}')
    logger.info(f"Sequencing {n_molecules} molecules to generate {reads} reads...")

    # Sample distinct templates without replacement
    # if seed is not None:
    #     np.random.seed(seed)
    selected = rng.choice(all_templates, size=n_molecules, replace=False)

    # Assign pass counts
    logger.info("Sampling number of passes per molecule")
    passes_dict = sample_molecule_passes(list(selected), movie_time, sp1, sp2, seed)

    # Split by passes
    logger.info("Splitting molecules by pass count")
    write_molecules_by_passes(list(selected), passes_dict, temp_dir, run_id)

    # Run pbsim in parallel
    pass_counts = sorted(set(passes_dict.values()), reverse=True)

    run_func = functools.partial(
        run_pbsim_batch,
        output_dir=temp_dir,
        run_id=run_id,
        pbsim_model=pbsim_model,
        seed=seed or 1
    )

    pbsim_threads = 1
    if threads > 1:
        pbsim_threads = threads // 2

    logger.info(f"Running pbsim with {pbsim_threads} threads")

    with multiprocessing.Pool(processes=pbsim_threads) as pool:
        with tqdm(total=len(pass_counts), unit="batch", leave=False) as pbar:
            for _ in pool.imap_unordered(run_func, pass_counts):
                pbar.update()

    # Merge subreads
    logger.info(f"Consolidating subreads")
    merge_and_sort_subreads(temp_dir, run_dir, run_id)

    # Generate CCS if tool is available
    if ccs_available:
        run_ccs_tool(run_dir, run_id, threads)

        # Downsample to target (pass temp_dir for molecule name lookup)
        sampled_ids, mapping, gross_ccs_produced = downsample_ccs_reads(run_dir, run_id, reads, temp_dir, seed)

        # Write mapping file
        with open(mapping_path, 'w') as f:
            for ccs_id in sorted(sampled_ids):
                f.write(f'{ccs_id}\t{mapping[ccs_id]}\n')

        # Convert to FASTQ/FASTA
        write_output_formats(run_dir, run_id, output_fastq)

        # Count reads per parent template
        read_template_counts = Counter()
        for ccs_id in sampled_ids:
            mol_name = mapping[ccs_id]
            parent_id = template_to_parent.get(mol_name, mol_name)
            read_template_counts[parent_id] += 1

        ccs_produced = len(sampled_ids)
    else:
        logger.warning("Stopping at subreads.bam - ccs tool not available")
        gross_ccs_produced = 0
        ccs_produced = 0
        read_template_counts = Counter()

    # Cleanup
    cleanup_intermediates(temp_dir)

    # Generate visualization plots
    logger.info("Generating summary plots...")
    viz.plot_pbccs_summary(list(selected), passes_dict, run_dir, run_id)

    # Return summary
    mean_passes = np.mean(list(passes_dict.values()))

    summary = {
        'templates_loaded': len(all_templates),
        'molecules_sequenced': n_molecules,
        'mean_passes': mean_passes,
        'gross_ccs_produced': gross_ccs_produced,
        'ccs_produced': ccs_produced,
        'target_reads': reads if ccs_available else 0,
        'ccs_available': ccs_available,
        'read_template_counts': dict(read_template_counts),
    }

    # logger.info(f"PacBio CCS simulation complete: {summary}")

    if read_template_counts.values():
        min_reads = min(read_template_counts.values())
        max_reads = max(read_template_counts.values())
        mean_reads = np.mean(list(read_template_counts.values()))
    else:
        min_reads = 0
        max_reads = 0
        mean_reads = 0.0

    min_passes = min(passes_dict.values())
    max_passes = max(passes_dict.values())

    # logger.info(f"ONT simulation complete: {summary}")
    logger.info(f"PacBio CCS simulation complete:\n"
                f"\t{summary['templates_loaded']} molecules loaded\n"
                f"\t{summary['molecules_sequenced']} molecules sequenced\n"
                f"\t{summary['mean_passes']:.2f} average number of subread passes (range {min_passes}-{max_passes})\n"
                f"\t{summary['gross_ccs_produced']} CCS reads produced\n"
                f"\t{summary['target_reads']} target reads\n"
                f"\t{summary['ccs_produced']} CCS reads saved\n"
                f"\tUMI family representation min-max (mean) reads: {min_reads}-{max_reads} ({mean_reads:.1f})")

    return summary
