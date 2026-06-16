"""
Visualization utilities for shumi simulation outputs.
"""

import logging
from pathlib import Path
from typing import List, Dict, Tuple

import matplotlib.pyplot as plt
import numpy as np

from .models.strands import Strand

logger = logging.getLogger(__name__)


def plot_length_histogram(lengths_list: List, output_path: str | Path):
    fig, ax = plt.subplots(figsize=(10, 10))
    ax.hist(lengths_list, bins=40, density=True, histtype='stepfilled', ec='k', lw=1.5)
    ax.set_xlabel("Length")
    ax.set_ylabel("Density")
    fig.tight_layout()
    fig.savefig(output_path, dpi=300)
    plt.close()

    logger.info(f"Saved lengths histogram to {output_path}")


def plot_passes_histogram(passes_dict: Dict[str, int], output_path: str | Path):
    """
    Plot histogram of number of sequencing passes per molecule.

    Args:
        passes_dict: Dictionary mapping molecule names to pass counts
        output_path: Path to save the figure
    """
    passes_values = list(passes_dict.values())

    fig, ax = plt.subplots(figsize=(8, 6))

    bins = np.arange(min(passes_values), max(passes_values) + 2) - 0.5
    ax.hist(passes_values, bins=bins, edgecolor='black', alpha=0.7)

    ax.set_xlabel('Number of Passes', fontsize=12)
    ax.set_ylabel('Count', fontsize=12)
    ax.set_title('Distribution of Sequencing Passes per Molecule', fontsize=14)
    ax.grid(axis='y', alpha=0.3)

    # Add statistics text
    mean_passes = np.mean(passes_values)
    median_passes = np.median(passes_values)
    stats_text = f'Mean: {mean_passes:.2f}\nMedian: {median_passes:.1f}\nN: {len(passes_values)}'
    ax.text(0.95, 0.95, stats_text, transform=ax.transAxes,
            verticalalignment='top', horizontalalignment='right',
            bbox=dict(boxstyle='round', facecolor='wheat', alpha=0.5))

    plt.tight_layout()
    plt.savefig(output_path, dpi=300)
    plt.close()

    logger.info(f"Saved passes histogram to {output_path}")


def plot_length_vs_passes(templates: List[Strand], passes_dict: Dict[str, int],
                          output_path: str | Path):
    """
    Plot scatter of molecule length vs number of passes.

    Args:
        templates: List of template molecules
        passes_dict: Dictionary mapping molecule names to pass counts
        output_path: Path to save the figure
    """
    lengths = []
    passes = []

    for template in templates:
        if template.name in passes_dict:
            lengths.append(len(template.sequence))
            passes.append(passes_dict[template.name])

    fig, ax = plt.subplots(figsize=(8, 6))

    ax.scatter(lengths, passes, alpha=0.5, s=20, edgecolors='none')

    ax.set_xlabel('Molecule Length (bp)', fontsize=12)
    ax.set_ylabel('Number of Passes', fontsize=12)
    ax.set_title('Molecule Length vs Sequencing Passes', fontsize=14)
    ax.grid(alpha=0.3)

    # Add trend line
    if len(lengths) > 1:
        z = np.polyfit(lengths, passes, 1)
        p = np.poly1d(z)
        x_trend = np.linspace(min(lengths), max(lengths), 100)
        ax.plot(x_trend, p(x_trend), "r--", alpha=0.8, linewidth=2,
                label=f'Trend: y={z[0]:.2e}x+{z[1]:.2f}')
        ax.legend()

    plt.tight_layout()
    plt.savefig(output_path, dpi=300)
    plt.close()

    logger.info(f"Saved length vs passes plot to {output_path}")


def plot_pbccs_summary(templates: List[Strand], passes_dict: Dict[str, int],
                       output_dir: str | Path, run_id: str):
    """
    Generate all PacBio CCS summary plots.

    Args:
        templates: List of template molecules
        passes_dict: Dictionary mapping molecule names to pass counts
        output_dir: Directory to save plots
        run_id: Run identifier for file naming
    """
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    # Passes histogram
    plot_passes_histogram(
        passes_dict,
        output_dir / f'{run_id}_passes_histogram.png'
    )

    # Length vs passes scatter
    plot_length_vs_passes(
        templates,
        passes_dict,
        output_dir / f'{run_id}_length_vs_passes.png'
    )


# =============================================================================
# PCR visualizations
# =============================================================================

def plot_template_counts_histogram(template_counts: Dict[str, int],
                                   output_path: str | Path,
                                   title_suffix: str = ""):
    """
    Plot histogram of molecule counts per template.

    Args:
        template_counts: Dictionary mapping template IDs to molecule counts
        output_path: Path to save the figure
        title_suffix: Additional text for the title
    """
    counts = list(template_counts.values())

    fig, ax = plt.subplots(figsize=(8, 6))

    ax.hist(counts, bins=50, edgecolor='black', alpha=0.7)

    ax.set_xlabel('Molecules per Template', fontsize=12)
    ax.set_ylabel('Number of Templates', fontsize=12)
    ax.set_title(f'Template Coverage Distribution{title_suffix}', fontsize=14)
    ax.grid(axis='y', alpha=0.3)

    # Add statistics
    mean_count = np.mean(counts)
    median_count = np.median(counts)
    stats_text = (f'Mean: {mean_count:.1f}\n'
                  f'Median: {median_count:.1f}\n'
                  f'Templates: {len(template_counts)}\n'
                  f'Total molecules: {sum(counts)}')
    ax.text(0.95, 0.95, stats_text, transform=ax.transAxes,
            verticalalignment='top', horizontalalignment='right',
            bbox=dict(boxstyle='round', facecolor='wheat', alpha=0.5))

    plt.tight_layout()
    plt.savefig(output_path, dpi=300)
    plt.close()

    logger.info(f"Saved template counts histogram to {output_path}")


def plot_template_counts_comparison(counts_full: Dict[str, int],
                                    counts_output: Dict[str, int],
                                    output_path: str | Path):
    """
    Plot scatter comparing template counts before/after downsampling.

    Args:
        counts_full: Template counts before downsampling
        counts_output: Template counts after downsampling
        output_path: Path to save the figure
    """
    # Align the counts
    all_templates = set(counts_full.keys()) | set(counts_output.keys())

    x_vals = []
    y_vals = []
    for template_id in all_templates:
        x_vals.append(counts_full.get(template_id, 0))
        y_vals.append(counts_output.get(template_id, 0))

    # Calculate downsampling ratio
    total_full = sum(counts_full.values())
    total_output = sum(counts_output.values())
    sampling_ratio = total_output / total_full if total_full > 0 else 1.0

    fig, ax = plt.subplots(figsize=(8, 8))

    ax.scatter(x_vals, y_vals, alpha=0.5, s=20, edgecolors='none')

    # Add reference line with correct slope (downsampling ratio)
    max_val = max(x_vals) if x_vals else 1
    ax.plot([0, max_val], [0, max_val * sampling_ratio], 'r--',
            alpha=0.5, linewidth=2,
            label=f'Expected (ratio={sampling_ratio:.3f})')

    ax.set_xlabel('Molecules per Template (Full Pool)', fontsize=12)
    ax.set_ylabel('Molecules per Template (Output)', fontsize=12)
    ax.set_title('Template Sampling: Full Pool vs Output', fontsize=14)
    ax.grid(alpha=0.3)
    ax.legend()

    plt.tight_layout()
    plt.savefig(output_path, dpi=300)
    plt.close()

    logger.info(f"Saved template comparison plot to {output_path}")


def plot_copy_mutation_heatmap(copy_mutation_pairs: List[Tuple[int, int]],
                               output_path: str | Path):
    """
    Plot 2D histogram heatmap of copy count vs mutation count.

    Args:
        copy_mutation_pairs: List of (copy_count, mutation_count) tuples
        output_path: Path to save the figure
    """
    if not copy_mutation_pairs:
        logger.warning("No copy-mutation data to plot")
        return

    copy_counts = [x[0] for x in copy_mutation_pairs]
    mutation_counts = [x[1] for x in copy_mutation_pairs]

    fig, ax = plt.subplots(figsize=(10, 8))

    # Create 2D histogram
    h, xedges, yedges, img = ax.hist2d(
        copy_counts, mutation_counts,
        bins=[np.arange(0, max(copy_counts) + 2) - 0.5,
              np.arange(0, max(mutation_counts) + 2) - 0.5],
        cmap='YlOrRd',
        cmin=1  # Don't show zeros
    )

    # Add colorbar
    cbar = plt.colorbar(img, ax=ax)
    cbar.set_label('Number of Molecules', fontsize=12)

    ax.set_xlabel('Copy Count', fontsize=12)
    ax.set_ylabel('Mutation Count', fontsize=12)
    ax.set_title('PCR Copy Events vs Mutations', fontsize=14)
    # ax.grid(alpha=0.2)

    plt.tight_layout()
    plt.savefig(output_path, dpi=300)
    plt.close()

    logger.info(f"Saved copy-mutation heatmap to {output_path}")


def plot_pcr_summary(metadata_full: Dict, metadata_output: Dict,
                     output_dir: str | Path, run_id: str):
    """
    Generate all PCR summary plots.

    Args:
        metadata_full: Metadata from full PCR pool
        metadata_output: Metadata from output sample
        output_dir: Directory to save plots
        run_id: Run identifier for file naming
    """
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    # 1. Template counts histogram (full pool)
    plot_template_counts_histogram(
        metadata_full['template_counts'],
        output_dir / f'{run_id}_pcr_template_counts_full.png',
        title_suffix=' (Full Pool)'
    )

    # 2. Template counts histogram (output)
    plot_template_counts_histogram(
        metadata_output['template_counts'],
        output_dir / f'{run_id}_pcr_template_counts_output.png',
        title_suffix=' (Output Sample)'
    )

    # 3. Template counts comparison scatter
    plot_template_counts_comparison(
        metadata_full['template_counts'],
        metadata_output['template_counts'],
        output_dir / f'{run_id}_pcr_template_sampling.png'
    )

    # 4. Copy vs mutation heatmap
    plot_copy_mutation_heatmap(
        metadata_output['copy_mutation_pairs'],
        output_dir / f'{run_id}_pcr_copy_mutation_heatmap.png'
    )


def plot_pcr_to_reads_comparison(pcr_counts: Dict[str, int],
                                 read_counts: Dict[str, int],
                                 output_path: str | Path):
    """
    Plot scatter comparing PCR molecule counts to final read counts per template.

    Args:
        pcr_counts: Template counts after PCR (full pool)
        read_counts: Template counts in final sequencing reads
        output_path: Path to save the figure
    """
    # Align the counts
    all_templates = set(pcr_counts.keys()) | set(read_counts.keys())

    x_vals = []
    y_vals = []
    for template_id in all_templates:
        x_vals.append(pcr_counts.get(template_id, 0))
        y_vals.append(read_counts.get(template_id, 0))

    # Calculate sampling ratio
    total_pcr = sum(pcr_counts.values())
    total_reads = sum(read_counts.values())
    sampling_ratio = total_reads / total_pcr if total_pcr > 0 else 1.0

    fig, ax = plt.subplots(figsize=(8, 8))

    ax.scatter(x_vals, y_vals, alpha=0.5, s=20, edgecolors='none')

    # Add reference line with correct slope
    max_val = max(x_vals) if x_vals else 1
    ax.plot([0, max_val], [0, max_val * sampling_ratio], 'r--',
            alpha=0.5, linewidth=2,
            label=f'Expected (ratio={sampling_ratio:.3f})')

    ax.set_xlabel('Molecules per Template (PCR Pool)', fontsize=12)
    ax.set_ylabel('Reads per Template (Sequencing)', fontsize=12)
    ax.set_title('PCR to Sequencing: Template Representation', fontsize=14)
    ax.grid(alpha=0.3)
    ax.legend()

    plt.tight_layout()
    plt.savefig(output_path, dpi=300)
    plt.close()

    logger.info(f"Saved PCR-to-reads comparison plot to {output_path}")
