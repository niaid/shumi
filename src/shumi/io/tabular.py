import logging
import csv

logger = logging.getLogger(__name__)


def write_mutations(fp_out, mutations):

    with open(fp_out, 'w', newline='') as f:
        writer = csv.writer(f, delimiter='\t')
        writer.writerow(['strand_name', 'mut_pos', 'mut_type', 'mut_info'])
        for strand_name in mutations:
            for mutation in mutations[strand_name]:
                mut_pos = mutation[0]
                mut_type = mutation[1]
                mut_info = mutation[2]
                writer.writerow([strand_name, mut_pos, mut_type, mut_info])


def parse_abundances(fp):
    """
       Read abundance TSV file.

       Format:
           - Column 0: sequence name
           - Column 1: abundance value
           - Additional columns: ignored
           - Header: auto-detected and skipped if present
           - Blank lines and comments (#): skipped

       Args:
           fp: Path to TSV file

       Returns:
           Dictionary mapping sequence_name -> abundance (normalized to sum=1.0)

       Examples:
           # With header
           name    abundance    length
           seq1    0.3         1000
           seq2    0.7         1200

           # Without header
           seq1    0.3
           seq2    0.7

           # Both work the same
       """
    abundances = {}
    first_line = True

    with open(fp, 'r') as f:
        for line in f:
            line = line.strip()

            # Skip blank lines and comments
            if not line or line.startswith('#'):
                continue

            parts = line.split('\t')

            if len(parts) < 2:
                logger.warning(f"Skipping line with <2 columns: {line}")
                continue

            name = parts[0]
            abundance_str = parts[1]

            # Skip header if first line and abundance column is not numeric
            if first_line:
                first_line = False
                try:
                    float(abundance_str)
                except ValueError:
                    logger.debug(f"Skipping header line: {line}")
                    continue

            # Parse abundance
            try:
                abundance = float(abundance_str)
                if abundance < 0:
                    logger.warning(f"Negative abundance for {name}: {abundance}")
                    continue
                abundances[name] = abundance
            except ValueError:
                logger.warning(f"Invalid abundance for {name}: {abundance_str}")
                continue

    if not abundances:
        raise ValueError(f"No valid abundances read from {fp}")

    # Normalize to sum = 1.0
    total = sum(abundances.values())
    abundances = {name: ab / total for name, ab in abundances.items()}

    logger.info(f"Loaded {len(abundances)} abundances from {fp}")

    return abundances


def export_template_csv(pcr_metadata, template_representation=None, pbccs_read_counts=None, ont_read_counts=None,
                        genericseq_read_counts=None, output_path=None, run_id="run"):
    """Export all PCR templates, including those lost during downsampling."""

    # Get all templates from PCR metadata
    pcr_full_counts = pcr_metadata['metadata_full']['template_counts']
    pcr_sampled_counts = pcr_metadata['metadata_output']['template_counts']

    # Per-cycle counts include every input template, even when its count is zero.
    template_representation = template_representation or {}
    all_templates = set(pcr_full_counts.keys()) | set(pcr_sampled_counts.keys())
    for counts in template_representation.values():
        all_templates.update(counts)

    # Set output path
    if output_path is None:
        output_path = f"{run_id}_template_summary.csv"

    # Write CSV
    with open(output_path, 'w', newline='') as csvfile:
        fieldnames = ['template_name', 'pcr_molecules_full', 'pcr_molecules_sampled',
                      'pbccs_reads', 'ont_reads', 'genericseq_reads'] + [cycle for cycle in template_representation]
        writer = csv.DictWriter(csvfile, fieldnames=fieldnames)

        # Write header
        writer.writeheader()

        # Write data rows
        for template in sorted(all_templates):
            row = {
                'template_name': template,
                'pcr_molecules_full': pcr_full_counts.get(template, 0),
                'pcr_molecules_sampled': pcr_sampled_counts.get(template, 0),
                'pbccs_reads': pbccs_read_counts.get(template, 0) if pbccs_read_counts else 'NA',
                'ont_reads': ont_read_counts.get(template, 0) if ont_read_counts else 'NA',
                'genericseq_reads': genericseq_read_counts.get(template, 0) if genericseq_read_counts else 'NA',
            }

            row.update({cycle: counts.get(template, 0)
                        for cycle, counts in template_representation.items()})

            writer.writerow(row)

    logger.info("Template summary CSV exported: %s", output_path)
    return output_path
