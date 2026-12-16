import gzip
from pathlib import Path
from typing import TextIO
from Bio.SeqIO.FastaIO import SimpleFastaParser
from Bio.SeqIO.QualityIO import FastqGeneralIterator

from ..models.population import RandomDirichletPopulation
from ..models.strands import Strand
from typing import List, Tuple

DNA_INPUT_BASES = set("ACGTU")
DNA_ALIGNMENT_CHARS = DNA_INPUT_BASES | {"-"}


def replace_fasta_suffix(path: str | Path, suffix: str) -> Path:
    """Replace .fa[.gz] or .fasta[.gz], or append the suffix for other names."""
    path = Path(path)
    name = path.name
    for fasta_suffix in ('.fasta.gz', '.fa.gz', '.fasta', '.fa'):
        if name.lower().endswith(fasta_suffix):
            name = name[:-len(fasta_suffix)]
            break
    return path.with_name(name + suffix)


def open_maybe_gzip(path: str | Path, mode: str = "wt") -> TextIO:
    """
    Open a file that may be gzipped based on its extension.
    mode: 'wt'(writing) or 'rt' (reading).
    """
    path = Path(path)
    if path.suffix == ".gz":
        return gzip.open(path, mode)
    else:
        return open(path, mode, encoding="utf-8")


def read_fasta(path: str | Path) -> List[Tuple[str, str]]:

    with open_maybe_gzip(path, 'rt') as f:
        parser = SimpleFastaParser(f)
        seqs = [(record[0], record[1].upper()) for record in parser]

    return seqs


def normalize_input_dna_sequence(sequence: str,
                                 source: str,
                                 allow_gaps: bool = False) -> str:
    """
    Validate input molecule/population sequence alphabet and normalize RNA U to DNA T.
    """
    sequence = sequence.upper()
    allowed_chars = DNA_ALIGNMENT_CHARS if allow_gaps else DNA_INPUT_BASES
    invalid_chars = sorted(set(sequence) - allowed_chars)

    if invalid_chars:
        allowed_message = "A, C, G, T, or U"
        if allow_gaps:
            allowed_message += " plus '-' for aligned population gaps"
        raise ValueError(
            f"{source} contains unsupported sequence character(s): "
            f"{', '.join(invalid_chars)}. Input sequences must contain only {allowed_message}."
        )

    return sequence.replace("U", "T")


def read_input_dna_fasta(path: str | Path,
                         allow_gaps: bool = False) -> List[Tuple[str, str]]:
    records = read_fasta(path)
    return [
        (
            header,
            normalize_input_dna_sequence(
                sequence=sequence,
                source=f"{path}:{header}",
                allow_gaps=allow_gaps,
            )
        )
        for header, sequence in records
    ]


def write_fasta(path: str | Path,
                seqs: List[Strand]) -> None:

    with open_maybe_gzip(path, mode='wt') as f:
        for seq in seqs:
            f.write(f'>{seq.name}\n{seq.sequence}\n')


def write_population_fasta(pop: RandomDirichletPopulation,
                           fasta_path: str | Path,
                           wrap: int = 80) -> None:
    """
    Write haplotypes + abundances to FASTA or FASTA.gz.

    FASTA header format:
        >hap{idx} abundance={abundance:.6f} role={BASE|VARIANT}

    Parameters
    ----------
    pop : RandomDirichletPopulation
        The population object returned by generate_random_dirichlet_population().
    fasta_path : str or Path
        Output path. If ends with .gz, gzip compression is used.
    wrap : int
        Line width for sequence wrapping (0 or None for no wrapping).
    """
    fasta_path = Path(fasta_path)

    with open_maybe_gzip(fasta_path, "wt") as f:
        for idx, (seq, abundance) in enumerate(zip(pop.haplotypes, pop.abundances)):
            role = "BASE" if idx == 0 else "VARIANT"
            header = f">RNA{idx+1}"
            f.write(header + "\n")

            if wrap and wrap > 0:
                for i in range(0, len(seq), wrap):
                    f.write(seq[i:i + wrap] + "\n")
            else:
                f.write(seq + "\n")


def get_fastq_read_names(fastq_path: str | Path) -> List[str]:
    with open_maybe_gzip(fastq_path, "rt") as fastq_file:
        names = [record[0] for record in FastqGeneralIterator(fastq_file)]
    return names
