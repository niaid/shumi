# shUMI outputs

shUMI saves files at each step of the simulation:

Population → UMI templates → PCR molecules → Sequencing reads

---

- [File names and locations](#file-names-and-locations)
- [Population outputs](#population-outputs)
- [UMI template outputs](#umi-template-outputs)
- [PCR molecule FASTA](#pcr-molecule-fasta)
- [PCR history HDF5](#pcr-history-hdf5)
- [Sequencing outputs](#sequencing-outputs)
- [Template summary CSV](#template-summary-csv)
- [Visualizations](#visualizations)
- [Logs](#logs)

## File names and locations

These are the default names for `shumi full`. `{run_id}` will be replaced with the
run name from your config. Files are saved under `out_dir`; your config can
change these names and paths.

| File or folder | Description |
| --- | --- |
| `{run_id}.molecules.fasta` | Starting population sequences |
| `{run_id}.abundances.tsv` | Relative abundance of each starting sequence |
| `{run_id}.templates.fasta` | UMI-tagged templates ready for PCR |
| `{run_id}.pcr_molecules.fasta` | Sampled PCR products ready for sequencing |
| `{run_id}.pcr_molecules.h5` | Histories of the sampled PCR products |
| `{run_id}.ccs.fastq.gz` | PacBio CCS reads |
| `{run_id}.ont.fastq.gz` | ONT reads |
| `{run_id}.genericseq.fastq.gz` | Generic simulated reads |
| `{run_id}_template_summary.csv` | Molecule and read counts for each template |
| `visualizations/` | Summary plots |

Sequencing files are produced for stages with `reads` greater than zero. Each
sequencing FASTQ also has a matching FASTA file, such as `{run_id}.ccs.fasta.gz`.
The combined summary CSV and pipeline plots are produced by `shumi full`.

You can connect stage inputs and outputs in the config:

```yaml
pcr:
  input_templates: "{umi.output_templates}"
  output_molecules: "{out_dir}/{run_id}.pcr_molecules.fasta"

genericseq:
  input_molecules: "{pcr.output_molecules}"
  output_fastq: "{out_dir}/{run_id}.genericseq.fastq.gz"
```

Derived files replace `.fa`, `.fasta`, `.fa.gz`, or `.fasta.gz` with their own
ending, regardless of letter case. For example, `templates.fasta.gz` produces
`templates.umi.fasta`, and `pcr_molecules.fasta` produces `pcr_molecules.h5`.
For other filenames, the new ending is added at the end. Derived files stay in
the same directory as their source FASTA.

## Population outputs

The population FASTA contains the starting sequence population, named `RNA1`,
`RNA2`, and so on. The abundance TSV contains their abundances.

| Abundance column | Description |
| --- | --- |
| `hap_index` | Sequence name, such as `RNA1` |
| `abundance` | Relative abundance |
| `length` | Sequence length, excluding alignment gaps |

When shUMI generates a random population with mutations, it also writes
`{run_id}.molecules.mutations.tsv`. Its columns are `hap_index`, `position`,
`ref_base`, and `alt_base`. In this mutation table, `hap_index` and `position`
start at zero: haplotype `0` is `RNA1`, and position `0` is the first base.
This file is not written for a clonal or user-supplied population.

## UMI template outputs

The final template FASTA contains the UMI-tagged sequences passed to PCR.
shUMI also saves files after each UMI-tagging step:

| File | Contains |
| --- | --- |
| `{run_id}.templates.fasta` | Final templates, including the configured tags and primers |
| `{run_id}.templates.umi.fasta` | Templates after the first tag, before adding the optional `fp` primer |
| `{run_id}.templates.umi.mutations.tsv` | Mutations from the first tagging step |
| `{run_id}.templates.2umi.fasta` | Templates after the second tag, in `2umi` mode |
| `{run_id}.templates.2umi.mutations.tsv` | Mutations from the second tagging step, in `2umi` mode |

A template name records its source and sampled UMI:

```text
template1_RNA1_umi=ACGTACGT
template2umi1_template1_RNA1_umi=ACGTACGT_umi2=TGCATGCA
```

Recombined templates also include `+recomb_<breakpoint>+<donor_name>`.

Both mutation TSVs use these columns:

| Column | Description |
| --- | --- |
| `strand_name` | Template name |
| `mut_pos` | Position in the sequence entering that tagging step, starting at zero |
| `mut_type` | `snv` (base substitution), `deletion`, or `insertion` |
| `mut_info` | Base change such as `A>G`, deletion length, or inserted bases |


## PCR molecule FASTA

`{run_id}.pcr_molecules.fasta` contains the sampled PCR products with mutations
applied and alignment gaps removed. The sample size is set by
`pcr.sampled_molecules`, up to the number of molecules available.

Each sequence has a header like this:

```text
>mol_1_template=<template_id>_copies=<n>_muts=<n>_recomb=<bool>_revcomp=<bool>
```

| Field | Description |
| --- | --- |
| `mol_1` | Molecule number in this file, starting at 1 |
| `template` | Name of the original PCR template |
| `copies` | Number of copying steps recorded in this molecule's history |
| `muts` | Number of recorded PCR mutation events |
| `recomb` | Whether the molecule's history includes recombination during PCR |
| `revcomp` | Whether the saved sequence was reverse-complemented |

`copies` is a history counter, not the abundance of a sequence. `muts` counts
PCR events, including insertions and deletions, but not recombination events.

By default, each saved sequence has a 50% chance of being reverse-complemented.
Set `pcr.no_orientation_shuffle: true` to keep the template orientation.

## PCR history HDF5

`{run_id}.pcr_molecules.h5` stores the histories of the same molecules saved in the PCR FASTA.

A molecule is stored as one or more **segments**: stretches of sequence from a
source template. Each segment has lists of substitutions, deletions, and
insertions, with the PCR cycle when each event happened. Segments let a
recombined molecule relate to the sequences of several templates.

### File structure

```text
{run_id}.pcr_molecules.h5
├── templates/
│   ├── ids
│   └── sequences
└── molecules/
    └── mol_<n>/
        ├── attributes: parent_template_id, copy_count, total_mutations
        ├── segments
        └── events/
            └── seg_<n>/
                ├── substitutions
                ├── deletions
                └── insertions
```

The two template datasets pair each ID with its aligned sequence. Each molecule
has these attributes:

| Attribute | Description |
| --- | --- |
| `parent_template_id` | Original PCR template name |
| `copy_count` | Copy counter, matching `copies` in the FASTA header |
| `total_mutations` | PCR event count, matching `muts` in the FASTA header |

The datasets inside each molecule contain these fields:

| Dataset | Fields |
| --- | --- |
| `segments` | `start`, `end`, `template_id` |
| `events/seg_<n>/substitutions` | `position`, `base`, `cycle` |
| `events/seg_<n>/deletions` | `position`, `length`, `cycle` |
| `events/seg_<n>/insertions` | `position`, `bases`, `cycle` |

- **Coordinates:** positions start at zero in the stored template alignment,
  including gap columns. A segment includes `start` and stops before `end`.
  Insertions go after their recorded position.
- **Cycles:** the first PCR cycle is `1`.
- **Numbering:** HDF5 starts at `mol_0`, which matches the first FASTA record,
  `mol_1`. `seg_0` refers to the first row of that molecule's `segments` dataset.
- **Data types:** numeric dataset fields are signed 32-bit integers. Template
  IDs and sequences are variable-length UTF-8 strings. Substitution `base` is a
  one-byte string; insertion `bases` is a fixed 50-byte string.
- **Empty events:** a segment's event group is present, but a mutation dataset
  is only created when that type of event occurred.

### Reading histories

Set `run_id` to your run name, then use shUMI's Python reader to inspect a file:

```python
from shumi.pcr_history import PCRHistoryReader

run_id = "your_run_id"
with PCRHistoryReader(f"shumi_out/{run_id}.pcr_molecules.h5") as history:
    print(history.get_summary_statistics())
    if history.get_all_molecule_ids():
        molecule = history.get_molecule("mol_0")
        print(molecule.parent_template_id)
        print(molecule.get_mutations())
```

The reader also supports filtering by mutation or copy count and grouping
molecules by parent template. See [pcr_history.py](../src/shumi/pcr_history.py). Use the PCR FASTA when you need the saved sequences.

## Sequencing outputs

Each sequencing stage writes reads in FASTQ and FASTA format, plus a table
linking each read to its source PCR molecule. These mapping tables have two
tab-separated columns and no header: **read ID** and **PCR molecule name**.
All mapping filenames follow `{run_id}.{stage}2molecule.txt`.

| Stage | Mapping file under `out_dir` |
| --- | --- |
| PacBio CCS | `{run_id}_pbccs/{run_id}.ccs2molecule.txt` |
| ONT | `{run_id}_ont/{run_id}.ont2molecule.txt` |
| Generic | `{run_id}_genericseq/{run_id}.genericseq2molecule.txt` |

Follow the mapping to a PCR molecule, then use its `template=` field to find
the UMI template. The source molecule name is stored only in the mapping table.

Simulations of PacBio also keep subread and consensus BAM files in `{run_id}_pbccs/`:

| File | Description |
| --- | --- |
| `{run_id}_pbccs.subreads.bam` | Simulated subreads |
| `{run_id}_pbccs.ccs_prelim.bam` | Consensus reads before sampling |
| `{run_id}_pbccs.ccs.bam` | Sampled consensus reads |
| `{run_id}_pbccs.ccs_sampled.txt` | IDs of the sampled reads |
| `{run_id}_pbccs_tmp.tar.gz` | Archived intermediate files |

CCS outputs are created when the `ccs` tool is available. Otherwise, the
PacBio stage saves subreads only, along with its intermediate files and plots. Note that the intermediate files can get large, so use caution when launching large simulations that produce 1M+ CCS reads.

## Template summary CSV

`{run_id}_template_summary.csv` gives one row for every template loaded into PCR and tracks the number of molecules from that template after each cycle and after downsampling for sequencing.

| Column | Description |
| --- | --- |
| `template_name` | Full template name |
| `pcr_molecules_full` | Molecules before the final output sample is taken |
| `pcr_molecules_sampled` | Molecules saved in the PCR outputs |
| `pbccs_reads` | Molecules in the CCS sequencing output |
| `ont_reads` | Molecules in the ONT sequencing output |
| `genericseq_reads` | Molecules in the generic sequencing output |
| `1`, `2`, … | Molecule count after each PCR cycle |

`NA` means the sequencing stage supplied no counts, for example because it was
skipped. `0` means no reads for that template when stage counts are available.
If `pcr.max_molecules` limits the PCR pool, counts reflect that smaller pool.

## Visualizations

A full run saves these plots in `visualizations/`. Sequencing comparison plots
are added only if that stage is requested.

| Filename | Description |
| --- | --- |
| `{run_id}_pcr_template_counts_full.png` | Molecules per template before output sampling |
| `{run_id}_pcr_template_counts_output.png` | Molecules per template in the saved sample |
| `{run_id}_pcr_template_sampling.png` | Template counts before and after sampling |
| `{run_id}_pcr_copy_mutation_heatmap.png` | Copy counters versus mutation counts |
| `{run_id}_post-pcr_lengths.png` | Estimated PCR molecule lengths |
| `{run_id}_pcr_to_ccs.png` | PCR template counts versus CCS read counts |
| `{run_id}_pcr_to_ont.png` | PCR template counts versus ONT read counts |
| `{run_id}_pcr_to_genericseq.png` | PCR template counts versus generic read counts |

PacBio pass plots are saved separately in `{run_id}_pbccs/` as
`{run_id}_pbccs_passes_histogram.png` and `{run_id}_pbccs_length_vs_passes.png`.

## Logs

Each command writes `shumi_<command>_<YYYYMMDD-HHMM>.log` in the CLI
`--out-dir` directory, which defaults to `shumi_out/`. Pass `--out-dir`
explicitly to keep the log and full-run outputs together.

The log records settings, progress, counts, and messages from external tools.
