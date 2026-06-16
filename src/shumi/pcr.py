from __future__ import annotations

import argparse
import random
import gc
import sys
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Tuple, Optional, Any

import numpy as np
import multiprocessing as mp
from tqdm import tqdm

from .io.fasta import read_fasta, open_maybe_gzip
from .pcr_history import PCRHistoryWriter
from .io.matrix import load_mutation_matrix, text_matrix
from .libs.seqlib import revcomp
import logging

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
        arg_dict["run_id"] = f"shumi_pcr_{arg_dict['seed']}"

    # if arg_dict["out_dir"] is None:
    #     arg_dict["out_dir"] = f"shumi_out_{arg_dict['seed']}/"

    if arg_dict["output_molecules"] is None:
        arg_dict["output_molecules"] = str(Path(arg_dict["out_dir"]).joinpath(f"{arg_dict['run_id']}.fasta"))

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


# =============================================================================
# Mutation models
# =============================================================================

class MutationModel:
    """Base class for mutation models."""

    def sample_mutation(self, original_base: str, rng: random.Random) -> str:
        """Return a mutated base given the original."""
        raise NotImplementedError


class UniformMutationModel(MutationModel):
    """Uniform mutation: equal probability to all other bases."""

    MUTATION_CHOICES = {
    'A': ['C', 'G', 'T'],
    'C': ['A', 'G', 'T'],
    'G': ['A', 'C', 'T'],
    'T': ['A', 'C', 'G']
}

    def sample_mutation(self, original_base: str, rng: random.Random) -> str:
        return rng.choice(self.MUTATION_CHOICES[original_base])


class TransitionTransversionModel(MutationModel):
    """
    Mutation model with transition/transversion bias.

    Transitions: A<->G, C<->T
    Transversions: purines<->pyrimidines
    """

    TRANSITIONS = {
        'A': 'G', 'G': 'A',
        'C': 'T', 'T': 'C'
    }

    TRANSVERSIONS = {
        'A': ['C', 'T'],
        'G': ['C', 'T'],
        'C': ['A', 'G'],
        'T': ['A', 'G']
    }

    def __init__(self, kappa: float = 2.0):
        """
        Args:
            kappa: Transition/transversion rate ratio (typically 2-4 for Taq)
        """
        self.kappa = kappa
        # Probability of transition vs transversion
        # P(transition) = kappa / (kappa + 2)
        # P(transversion) = 2 / (kappa + 2)
        self.p_transition = kappa / (kappa + 2)

    def sample_mutation(self, original_base: str, rng: random.Random) -> str:
        if rng.random() < self.p_transition:
            # Transition
            return self.TRANSITIONS[original_base]
        else:
            # Transversion
            return rng.choice(self.TRANSVERSIONS[original_base])


class MatrixMutationModel(MutationModel):
    """
    General mutation model with arbitrary substitution matrix.
    Matrix[i,j] = P(base_i -> base_j | mutation occurs)
    """

    BASES = ['A', 'C', 'G', 'T']
    BASE_TO_IDX = {'A': 0, 'C': 1, 'G': 2, 'T': 3}

    def __init__(self, matrix: np.ndarray):
        """
        Args:
            matrix: 4x4 array where matrix[i,j] = P(i->j | mutation)
                   Rows should sum to 1.0 (excluding diagonal)
        """
        if matrix.shape != (4, 4):
            raise ValueError("Mutation matrix must be 4x4")

        self.matrix = np.array(matrix, dtype=np.float64)
        # Normalize rows (excluding diagonal)
        for i in range(4):
            self.matrix[i, i] = 0  # Can't mutate to self
            row_sum = self.matrix[i].sum()
            if row_sum > 0:
                self.matrix[i] /= row_sum

        # Precompute cumulative distributions for sampling
        self.cumsum = np.cumsum(self.matrix, axis=1)

    def sample_mutation(self, original_base: str, rng: random.Random) -> str:
        idx = self.BASE_TO_IDX[original_base]
        r = rng.random()
        # Find which base we mutate to
        for j, cumprob in enumerate(self.cumsum[idx]):
            if r <= cumprob:
                return self.BASES[j]
        return self.BASES[-1]  # Fallback


# =============================================================================
# Event and molecule model
# =============================================================================

@dataclass(slots=True)
class MutationEvent:
    position: int  # alignment coordinate (0-based)
    base: str  # new base (A/C/G/T)
    cycle: int  # PCR cycle when mutation occurred


@dataclass(slots=True)
class DeletionEvent:
    position: int  # alignment coordinate (0-based)
    length: int  # number of positions deleted
    cycle: int  # PCR cycle when deletion occurred


@dataclass(slots=True)
class InsertionEvent:
    position: int  # alignment coordinate (0-based, insert AFTER this position)
    bases: str  # inserted sequence
    cycle: int  # PCR cycle when insertion occurred


@dataclass(slots=True)
class Segment:
    """
    Represents a contiguous interval [start, end) in alignment space derived
    from one template, with local event lists.
    """
    start: int
    end: int
    template_id: str
    subs: List[MutationEvent] = field(default_factory=list)
    dels: List[DeletionEvent] = field(default_factory=list)
    ins: List[InsertionEvent] = field(default_factory=list)


@dataclass(slots=True)
class Molecule:
    """
    Molecule as a mosaic of segments, each with its own events.
    """
    segments: List[Segment]
    parent_template_id: str  # Original template this lineage started from
    copy_count: int = 0  # Number of times this lineage was copied
    total_mutations: int = 0  # Total mutation events (subs + dels + ins)
    recombinant: bool = False  # Whether or not molecule has experienced PCR recombination


# =============================================================================
# Efficient cloning and event application
# =============================================================================

def clone_segment(seg: Segment) -> Segment:
    """Deep copy a segment, preserving mutation cycle information."""
    return Segment(
        start=seg.start,
        end=seg.end,
        template_id=seg.template_id,
        subs=list(seg.subs),  # MutationEvents with cycle info preserved
        dels=list(seg.dels),  # DeletionEvents with cycle info preserved
        ins=list(seg.ins),  # InsertionEvents with cycle info preserved
    )


def clone_molecule(mol: Molecule) -> Molecule:
    """Deep copy a molecule, incrementing copy count."""
    return Molecule(
        segments=[clone_segment(s) for s in mol.segments],
        parent_template_id=mol.parent_template_id,
        copy_count=mol.copy_count + 1,
        total_mutations=mol.total_mutations,
        recombinant=mol.recombinant
    )


def count_segment_events(seg: Segment) -> int:
    """Count all mutation events stored on a segment."""
    return len(seg.subs) + len(seg.dels) + len(seg.ins)


def count_molecule_events(mol: Molecule) -> int:
    """Count all mutation events stored across a molecule."""
    return sum(count_segment_events(seg) for seg in mol.segments)


def add_mutation_inplace(mol: Molecule, pos: int, base: str, cycle: int) -> None:
    """Add mutation to molecule in-place with cycle information."""
    for seg in mol.segments:
        if seg.start <= pos < seg.end:
            seg.subs.append(MutationEvent(position=pos, base=base, cycle=cycle))
            mol.total_mutations += 1
            return


def add_deletion_inplace(mol: Molecule, pos: int, length: int, cycle: int) -> None:
    """Add deletion to molecule in-place with cycle information."""
    for seg in mol.segments:
        if seg.start <= pos < seg.end:
            seg.dels.append(DeletionEvent(position=pos, length=length, cycle=cycle))
            mol.total_mutations += 1
            return


def add_insertion_inplace(mol: Molecule, pos: int, bases: str, cycle: int) -> None:
    """Add insertion to molecule in-place with cycle information."""
    for seg in mol.segments:
        if seg.start <= pos < seg.end:
            seg.ins.append(InsertionEvent(position=pos, bases=bases, cycle=cycle))
            mol.total_mutations += 1
            return


# =============================================================================
# Recombination (single-breakpoint)
# =============================================================================

def recombine(parent: Molecule, donor: Molecule, bp: int, aln_len: int) -> Molecule:
    """
    Single-breakpoint recombination:
      - [0, bp) comes from donor (5' end)
      - [bp, aln_len) comes from parent (3' end, preserves UMI)

    Parent template ID is preserved since 3' end stays with parent.
    """
    if not (0 <= bp <= aln_len):
        bp = max(0, min(bp, aln_len))

    new_segments: List[Segment] = []

    # Phase 1: Donor prefix [0, bp)
    for s in donor.segments:
        if s.end <= bp:
            # Entire segment is before breakpoint
            new_segments.append(clone_segment(s))
        elif s.start < bp:
            # Segment spans breakpoint, split it
            prefix = Segment(
                start=s.start,
                end=bp,
                template_id=s.template_id,
                subs=[e for e in s.subs if e.position < bp],
                dels=[d for d in s.dels if d.position < bp],
                ins=[i for i in s.ins if i.position < bp],
            )
            new_segments.append(prefix)
            break
        else:
            # s.start >= bp: no more donor segments
            break

    # Phase 2: Parent suffix [bp, aln_len) - preserves 3' UMI
    for s in parent.segments:
        if s.end <= bp:
            # Skip segments entirely before breakpoint
            continue
        elif s.start < bp:
            # Segment spans breakpoint, take suffix
            suffix = Segment(
                start=bp,
                end=s.end,
                template_id=s.template_id,
                subs=[e for e in s.subs if e.position >= bp],
                dels=[d for d in s.dels if d.position >= bp],
                ins=[i for i in s.ins if i.position >= bp],
            )
            new_segments.append(suffix)
        else:
            # Entire segment is after breakpoint
            new_segments.append(clone_segment(s))

    # Create recombinant molecule with parent's template ID (3' end preserved)
    return Molecule(
        segments=new_segments,
        parent_template_id=parent.parent_template_id,
        copy_count=parent.copy_count + 1,
        total_mutations=sum(count_segment_events(seg) for seg in new_segments),
        recombinant=True,
    )


# =============================================================================
# Sequence realization
# =============================================================================

def realize_segment(seg: Segment, template_seq: str) -> str:
    """
    Realize a single segment into a concrete sequence with events applied.
    """
    # Extract base sequence (removing gaps)
    base_seq = list(template_seq[seg.start:seg.end])
    base_seq = [b for b in base_seq if b != '-']

    # Build position mapping: alignment_pos -> seq_pos
    # This is needed because deletions/insertions change indexing
    aln_to_seq = {}
    seq_idx = 0
    for aln_pos in range(seg.start, seg.end):
        if template_seq[aln_pos] != '-':
            aln_to_seq[aln_pos] = seq_idx
            seq_idx += 1

    # Apply deletions (high to low to avoid index shifting issues)
    for d in sorted(seg.dels, key=lambda x: x.position, reverse=True):
        if d.position in aln_to_seq:
            start_idx = aln_to_seq[d.position]
            end_idx = start_idx + d.length
            del base_seq[start_idx:min(end_idx, len(base_seq))]

    # Rebuild mapping after deletions
    aln_to_seq = {}
    seq_idx = 0
    for aln_pos in range(seg.start, seg.end):
        if template_seq[aln_pos] != '-':
            # Check if this position was deleted
            deleted = any(d.position <= aln_pos < d.position + d.length
                          for d in seg.dels)
            if not deleted and seq_idx < len(base_seq):
                aln_to_seq[aln_pos] = seq_idx
                seq_idx += 1

    # Apply substitutions
    for m in seg.subs:
        if m.position in aln_to_seq:
            idx = aln_to_seq[m.position]
            if 0 <= idx < len(base_seq):
                base_seq[idx] = m.base

    # Apply insertions (high to low)
    for ins in sorted(seg.ins, key=lambda x: x.position, reverse=True):
        if ins.position in aln_to_seq:
            idx = aln_to_seq[ins.position] + 1
        elif ins.position < seg.start:
            idx = 0
        else:
            idx = len(base_seq)
        base_seq[idx:idx] = list(ins.bases)

    return "".join(base_seq)


def realize_molecule(mol: Molecule, templates: Dict[str, str]) -> str:
    """Realize full molecule sequence."""
    parts: List[str] = []
    for seg in mol.segments:
        parts.append(realize_segment(seg, templates[seg.template_id]))
    return "".join(parts)


# =============================================================================
# Gap detection memmap
# =============================================================================

def build_base_matrix(templates: Dict[str, str]) -> Tuple[np.ndarray, List[str]]:
    """Build boolean base matrix: True = base, False = gap '-'."""
    template_ids = list(templates.keys())
    aln_len = len(next(iter(templates.values())))
    mat = np.zeros((len(template_ids), aln_len), dtype=bool)
    for i, tid in enumerate(template_ids):
        seq = templates[tid]
        for j, base in enumerate(seq):
            mat[i, j] = (base != '-')
    return mat, template_ids


def create_base_mask_memmap(templates: Dict[str, str], out_dir: str) -> Tuple[str, List[str], int]:
    """Pack base matrix into bit-packed memmap."""
    base_matrix, template_ids = build_base_matrix(templates)
    aln_len = base_matrix.shape[1]
    packed = np.packbits(base_matrix, axis=1, bitorder="little")

    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    mm_path = out_dir / "base_masks.memmap"
    if mm_path.exists():
        mm_path.unlink()

    mm = np.memmap(mm_path, mode="w+", dtype=np.uint8, shape=packed.shape)
    mm[:] = packed[:]
    mm.flush()
    del mm

    return str(mm_path), template_ids, aln_len


# =============================================================================
# Multiprocessing: globals and worker
# =============================================================================

# Globals set in workers
BASE_MASKS: None | np.memmap
ALN_LEN: None | int
TEMPLATE_IDS: None | List
TEMPLATE_INDEX: None | Dict
TEMPLATES: None | Dict
TEMPLATE_BASE_POSITIONS: None | Dict[str, np.ndarray]
MUTATION_MODEL: None | UniformMutationModel | TransitionTransversionModel | MatrixMutationModel

BASE_MASKS = None
ALN_LEN = None
TEMPLATE_IDS = None
TEMPLATE_INDEX = None
TEMPLATES = None
TEMPLATE_BASE_POSITIONS = None
MUTATION_MODEL = None


def init_worker(mm_path: str, aln_len: int, template_ids: List[str],
                templates: Dict[str, str], mutation_model_type: str,
                mutation_model_params: dict):
    """Initialize worker process."""
    global BASE_MASKS, ALN_LEN, TEMPLATE_IDS, TEMPLATE_INDEX, TEMPLATES, TEMPLATE_BASE_POSITIONS, MUTATION_MODEL

    ALN_LEN = int(aln_len)
    TEMPLATE_IDS = list(template_ids)
    TEMPLATE_INDEX = {tid: i for i, tid in enumerate(TEMPLATE_IDS)}
    TEMPLATES = dict(templates)
    TEMPLATE_BASE_POSITIONS = {
        tid: np.fromiter((idx for idx, base in enumerate(seq) if base != '-'), dtype=np.int32)
        for tid, seq in TEMPLATES.items()
    }

    n_templates = len(TEMPLATE_IDS)
    n_bytes = (ALN_LEN + 7) // 8
    BASE_MASKS = np.memmap(mm_path, mode="r", dtype=np.uint8,
                           shape=(n_templates, n_bytes))

    # Initialize mutation model
    if mutation_model_type == 'uniform':
        MUTATION_MODEL = UniformMutationModel()
    elif mutation_model_type == 'kappa':
        MUTATION_MODEL = TransitionTransversionModel(
            kappa=mutation_model_params.get('kappa', 2.0))
    elif mutation_model_type == 'matrix':
        MUTATION_MODEL = MatrixMutationModel(
            matrix=mutation_model_params['matrix'])
    else:
        raise ValueError(f"Unknown mutation model: {mutation_model_type}")


def is_base_at_position(template_id: str, pos: int) -> bool:
    """Check if position is a real base (not gap) for given template."""
    idx = TEMPLATE_INDEX[template_id]
    row = BASE_MASKS[idx]
    return ((row[pos >> 3] >> (pos & 7)) & 1) == 1


def get_base_at_position(template_id: str, pos: int) -> Optional[str]:
    """Get the base at an alignment position, or None if gap."""
    if not is_base_at_position(template_id, pos):
        return '-'
    return TEMPLATES[template_id][pos]


def segment_has_base_at_position(seg: Segment, pos: int) -> bool:
    """Check whether a segment currently retains a template-derived base at a position."""
    if not (seg.start <= pos < seg.end):
        return False
    if not is_base_at_position(seg.template_id, pos):
        return False
    return not any(d.position <= pos < d.position + d.length for d in seg.dels)


def segment_base_at_position(seg: Segment, pos: int) -> Optional[str]:
    """Return the current base for a segment position after applying segment-local events."""
    if not segment_has_base_at_position(seg, pos):
        return '-'

    for sub in reversed(seg.subs):
        if sub.position == pos:
            return sub.base

    return TEMPLATES[seg.template_id][pos]


def get_segment_base_positions(seg: Segment) -> List[int]:
    """Return alignment coordinates for real template bases in a segment."""
    template_positions = TEMPLATE_BASE_POSITIONS[seg.template_id]
    left = int(np.searchsorted(template_positions, seg.start, side="left"))
    right = int(np.searchsorted(template_positions, seg.end, side="left"))
    if not seg.dels:
        return template_positions[left:right].tolist()
    return [int(pos) for pos in template_positions[left:right] if segment_has_base_at_position(seg, int(pos))]


def get_segment_base_count(seg: Segment) -> int:
    """Return the number of currently extant template-derived bases in a segment."""
    template_positions = TEMPLATE_BASE_POSITIONS[seg.template_id]
    left = int(np.searchsorted(template_positions, seg.start, side="left"))
    right = int(np.searchsorted(template_positions, seg.end, side="left"))
    if not seg.dels:
        return right - left
    return len(get_segment_base_positions(seg))


def sample_indel_length(rng: random.Random, a: float, b: float, max_len: int) -> int:
    """Sample indel length from Beta distribution."""
    if max_len == 1:
        return 1
    # Beta distribution scaled to [1, max_len]
    u = rng.betavariate(a, b)
    length = max(1, min(max_len, int(u * max_len) + 1))
    return length


def apply_errors_to_molecule(
    mol: Molecule,
    cycle_num: int,
    error_rate: float,
    del_rate: float,
    ins_rate: float,
    del_a: float,
    del_b: float,
    del_max: int,
    ins_a: float,
    ins_b: float,
    ins_max: int,
    rng: random.Random,
    np_rng: np.random.RandomState,
) -> Molecule:
    """Apply PCR errors to a child molecule in place."""
    for seg in mol.segments:
        seg_len = get_segment_base_count(seg)

        expected_subs = error_rate * seg_len
        expected_dels = del_rate * seg_len
        expected_ins = ins_rate * seg_len

        n_subs = np_rng.poisson(expected_subs)
        n_dels = np_rng.poisson(expected_dels)
        n_ins = np_rng.poisson(expected_ins)

        if n_subs == 0 and n_dels == 0 and n_ins == 0:
            continue

        if seg_len > 0 and (n_subs > 0 or n_dels > 0):
            base_positions = get_segment_base_positions(seg)
        else:
            base_positions = []

        if n_subs > 0:
            sub_positions = [rng.choice(base_positions) for _ in range(n_subs)]
            for pos in sub_positions:
                base = segment_base_at_position(seg, pos)
                if base != '-':
                    new_base = MUTATION_MODEL.sample_mutation(base, rng)
                    add_mutation_inplace(mol, pos, new_base, cycle_num)

        if n_dels > 0:
            del_positions = [rng.choice(base_positions) for _ in range(n_dels)]
            for pos in del_positions:
                if segment_has_base_at_position(seg, pos):
                    length = sample_indel_length(rng, del_a, del_b, del_max)
                    add_deletion_inplace(mol, pos, length, cycle_num)

        if n_ins > 0 and seg.end > seg.start:
            ins_positions = [rng.randrange(seg.start, seg.end) for _ in range(n_ins)]
            for pos in ins_positions:
                length = sample_indel_length(rng, ins_a, ins_b, ins_max)
                bases = "".join(rng.choice(['A', 'C', 'G', 'T']) for _ in range(length))
                add_insertion_inplace(mol, pos, bases, cycle_num)

    return mol


def get_mol_length(mol: Molecule, templates: Dict[str, str]) -> int:
    total_len = 0
    for segment in mol.segments:
        parent_template = segment.template_id
        insertions = segment.ins
        deletions = segment.dels
        start = segment.start
        end = segment.end
        parent_len = end - start - templates[parent_template][start:end].count('-')
        for insertion in insertions:
            parent_len += len(insertion.bases)
        for deletion in deletions:
            parent_len -= deletion.length
        total_len += parent_len
    return total_len


def worker_process_chunk(args):
    """
    Worker function for one cycle on a chunk of molecules.
    """
    (chunk_id, molecules, cycle_num, error_rate, del_rate, ins_rate,
     recomb_rate, copy_prob, del_a, del_b, del_max, ins_a, ins_b, ins_max,
     root_seed) = args

    rng_seed = root_seed + cycle_num * 100000 + chunk_id
    rng = random.Random(rng_seed)
    np_rng = np.random.RandomState(rng_seed)

    new_mols: List[Molecule] = []
    donor_indices = list(range(len(molecules)))

    for parent in molecules:
        # Keep parent
        new_mols.append(parent)

        # Decide whether to copy
        if rng.random() >= copy_prob:
            continue

        # Clone parent for child
        child = clone_molecule(parent)

        # Recombination
        if rng.random() < recomb_rate and len(molecules) > 1:
            donor_idx = rng.choice(donor_indices)
            donor = molecules[donor_idx]
            bp = rng.randrange(0, ALN_LEN + 1)
            child = recombine(child, donor, bp, ALN_LEN)

        child = apply_errors_to_molecule(
            mol=child,
            cycle_num=cycle_num,
            error_rate=error_rate,
            del_rate=del_rate,
            ins_rate=ins_rate,
            del_a=del_a,
            del_b=del_b,
            del_max=del_max,
            ins_a=ins_a,
            ins_b=ins_b,
            ins_max=ins_max,
            rng=rng,
            np_rng=np_rng,
        )

        new_mols.append(child)

    return new_mols


def worker_process_children_only_chunk(args):
    """Optimized worker path that returns only newly created children."""
    (chunk_id, molecules, cycle_num, error_rate, del_rate, ins_rate,
     recomb_rate, copy_prob, del_a, del_b, del_max, ins_a, ins_b, ins_max,
     root_seed) = args

    rng_seed = root_seed + cycle_num * 100000 + chunk_id
    rng = random.Random(rng_seed)
    np_rng = np.random.RandomState(rng_seed)

    if not molecules:
        return []

    copy_mask = np_rng.random_sample(len(molecules)) < copy_prob
    copied_local_indices = np.flatnonzero(copy_mask)
    if copied_local_indices.size == 0:
        return []

    if recomb_rate > 0.0 and len(molecules) > 1:
        recomb_flags = np_rng.random_sample(copied_local_indices.size) < recomb_rate
    else:
        recomb_flags = np.zeros(copied_local_indices.size, dtype=bool)

    new_children: List[Tuple[int, Molecule]] = []
    for child_idx, local_idx in enumerate(copied_local_indices.tolist()):
        parent = molecules[local_idx]
        child = clone_molecule(parent)

        if recomb_flags[child_idx]:
            donor = molecules[int(np_rng.randint(0, len(molecules)))]
            bp = int(np_rng.randint(0, ALN_LEN + 1))
            child = recombine(child, donor, bp, ALN_LEN)

        child = apply_errors_to_molecule(
            mol=child,
            cycle_num=cycle_num,
            error_rate=error_rate,
            del_rate=del_rate,
            ins_rate=ins_rate,
            del_a=del_a,
            del_b=del_b,
            del_max=del_max,
            ins_a=ins_a,
            ins_b=ins_b,
            ins_max=ins_max,
            rng=rng,
            np_rng=np_rng,
        )

        new_children.append((local_idx, child))

    return new_children


# =============================================================================
# Initial molecule creation
# =============================================================================

def make_initial_molecules(templates: Dict[str, str]) -> List[Molecule]:
    """Create one molecule per template."""
    aln_len = len(next(iter(templates.values())))
    mols: List[Molecule] = []
    for tid in templates:
        seg = Segment(start=0, end=aln_len, template_id=tid)
        mol = Molecule(
            segments=[seg],
            parent_template_id=tid,
            copy_count=0,
            total_mutations=0
        )
        mols.append(mol)
    return mols


# =============================================================================
# Main PCR simulation
# =============================================================================

def simulate_pcr(templates: Dict[str, str],
                 cycles: int,
                 processes: int,
                 chunk_size: int,
                 error_rate: float,
                 del_rate: float,
                 ins_rate: float,
                 recomb_rate: float,
                 copy_prob: float,
                 max_molecules: int,
                 del_a: float,
                 del_b: float,
                 del_max: int,
                 ins_a: float,
                 ins_b: float,
                 ins_max: int,
                 mutation_model: str,  # e.g., "kappa"
                 mutation_params: dict = None,
                 run_id: str = 'shumi',
                 seed: Optional[int] = 1234):
    """
    High-level PCR simulation loop.
    """
    if mutation_params is None:
        mutation_params = {'kappa': mutation_params} if mutation_model == 'kappa' else {}

    rng = np.random.RandomState(seed)

    # Build memmap
    work_dir = f".shumi_pcr_work/{run_id}/"
    mm_path, template_ids, aln_len = create_base_mask_memmap(templates, work_dir)

    # Initial molecules
    molecules = make_initial_molecules(templates)
    avg_len = np.mean([get_mol_length(mol, templates) for mol in molecules])
    logger.info(f"Initialized {len(molecules)} template molecules, aln_len={aln_len}, avg_len={avg_len:.1f}")

    # Log utilized model parameters
    if mutation_model == 'uniform':
        logger.info(f"Using uniform model of mutations: rate = {error_rate}")
    if mutation_model == 'kappa':
        logger.info(f"Using kappa model of mutations: rate = {error_rate}; "
                    f"kappa = {mutation_params['kappa']}")
    if mutation_model == 'matrix':
        mutation_params['matrix'] = np.array(mutation_params['matrix'])
        logger.info(f"Using matrix model of mutations: rate = {error_rate}; "
                    f"matrix = {text_matrix(mutation_params['matrix'])}")

    if del_rate > 0.0:
        logger.info(f"Using deletion model: del_rate = {del_rate}; "
                    f"length model = BetaBinomial(n={del_max}, alpha={del_a}, beta={del_b})")
    else:
        logger.info(f"Not using deletion model (del_rate=0.0)")

    if ins_rate > 0.0:
        logger.info(f"Using insertion model: ins_rate = {ins_rate}; "
                    f"length model = BetaBinomial(n={ins_max}, alpha={ins_a}, beta={ins_b})")
    else:
        logger.info(f"Not using insertion model (ins_rate=0.0)")

    # Multiprocessing pool
    if processes <= 1:
        pool = None
        init_worker(mm_path, aln_len, template_ids, templates,
                    mutation_model, mutation_params)
    else:
        pool = mp.Pool(
            processes=processes,
            initializer=init_worker,
            initargs=(mm_path, aln_len, template_ids, templates,
                      mutation_model, mutation_params))

    # Dictionary to track template representation through cycles
    template_counts_by_cycle = dict()

    # Run cycles
    for cycle in range(cycles):
        logger.info(f"Cycle {cycle + 1}/{cycles}, input molecules={len(molecules)}")

        # Chunk molecules
        chunks: List[List[Molecule]] = []
        for i in range(0, len(molecules), chunk_size):
            chunks.append(molecules[i:i + chunk_size])

        tasks = [
            (chunk_id, chunk, cycle+1, error_rate, del_rate, ins_rate,
             recomb_rate, copy_prob, del_a, del_b, del_max, ins_a, ins_b, ins_max, seed)
            for chunk_id, chunk in enumerate(chunks)
        ]

        # Process chunks
        new_molecules: List[Molecule] = []
        with tqdm(total=len(tasks), desc=f"Cycle {cycle + 1}", leave=False,
                  unit='batches') as pbar:
            if pool is None:
                for t in tasks:
                    chunk_result = worker_process_chunk(t)
                    new_molecules.extend(chunk_result)
                    pbar.update()
            else:
                gc.disable()
                try:
                    try:
                        # for chunk_result in pool.imap_ordered(worker_process_chunk, tasks):
                        for chunk_result in pool.imap(worker_process_chunk, tasks):
                            new_molecules.extend(chunk_result)
                            pbar.update()
                    except KeyboardInterrupt as e:
                        logger.info("Run interrupted by KeyboardInterrupt")
                        pool.terminate()
                        sys.exit(1)
                        raise e
                    except Exception as e:
                        logger.info("Run interrupted by unknown error")
                        pool.terminate()
                        raise e
                        # sys.exit(1)

                finally:
                    gc.enable()
                    logger.debug("Performing garbage collection")
                    gc.collect()

        # Downsample if needed
        if max_molecules and len(new_molecules) > max_molecules:
            logger.info(f"Cycle output molecules: {len(new_molecules)}; Downsampling to {max_molecules}")
            indices = rng.choice(len(new_molecules), size=max_molecules, replace=False)
            molecules = [new_molecules[i] for i in indices]
        else:
            molecules = new_molecules

        lengths = [get_mol_length(mol, templates) for mol in molecules]
        mean_len = np.mean(lengths)
        min_len = np.min(lengths)
        max_len = np.max(lengths)
        logger.info(f"Mean molecule length: {mean_len:.1f} (range: {min_len}-{max_len})")

        template_representation = {template: 0 for template in templates}
        for mol in molecules:
            template_representation[mol.parent_template_id] += 1

        template_counts_by_cycle[cycle + 1] = template_representation
        mean_counts = np.mean(list(template_representation.values()))
        min_counts = np.min(list(template_representation.values()))
        max_counts = np.max(list(template_representation.values()))
        logger.info(f"Mean template representation: {mean_counts:.1f} (range: {min_counts}-{max_counts})")

    if pool is not None:
        pool.close()
        pool.join()

    logger.info(f"Finished PCR: {len(molecules)} molecules after {cycles} cycles")

    return molecules, template_counts_by_cycle


# =============================================================================
# Metadata collection
# =============================================================================

def collect_molecule_metadata(molecules: List[Molecule],
                              templates: Dict[str, str]) -> Dict:
    """
    Collect metadata from final molecule pool.

    Returns:
        Dictionary with:
        - template_counts: Count of molecules per parent template
        - copy_counts: Distribution of copy counts
        - mutation_counts: Distribution of mutation counts
        - copy_mutation_pairs: List of (copy_count, mutation_count) tuples
    """
    from collections import Counter

    template_counts = Counter()
    copy_counts = []
    mutation_counts = []
    copy_mutation_pairs = []
    lengths = []

    for mol in molecules:
        template_counts[mol.parent_template_id] += 1
        copy_counts.append(mol.copy_count)
        mutation_counts.append(mol.total_mutations)
        copy_mutation_pairs.append((mol.copy_count, mol.total_mutations))
        lengths.append(get_mol_length(mol, templates))

    return {
        'template_counts': dict(template_counts),
        'copy_counts': copy_counts,
        'mutation_counts': mutation_counts,
        'copy_mutation_pairs': copy_mutation_pairs,
        'lengths': lengths
    }


# =============================================================================
# Entry point
# =============================================================================

def run_pcr(cfg):
    """Run PCR simulation from configuration."""

    # Load templates
    templates = {record[0]: record[1] for record in read_fasta(cfg['input_templates'])}

    if cfg['mutation_matrix']:
        mutation_model = 'matrix'
        mutation_params = {'matrix': load_mutation_matrix(cfg['mutation_matrix'])}
    elif (cfg['mutation_kappa'] is not None) and (cfg['mutation_kappa'] != 1.0):
        mutation_model = 'kappa'
        mutation_params = {'kappa': cfg['mutation_kappa']}
    else:
        mutation_model = 'uniform'
        mutation_params = {}


    config_txt = '\n\t'.join([f'{key} = {cfg[key]}' for key in cfg])
    logger.info(f'Running PCR simulation – configuration:\n\t{config_txt}')

    # Run simulation
    final_mols, template_counts = simulate_pcr(
        templates=templates,
        cycles=int(cfg['cycles']),
        processes=int(cfg['threads']),
        chunk_size=int(cfg['chunk_size']),
        error_rate=float(cfg['error_rate']),
        del_rate=float(cfg['del_rate']),
        ins_rate=float(cfg['ins_rate']),
        recomb_rate=float(cfg['recomb_rate']),
        copy_prob=float(cfg['copy_prob']),
        max_molecules=int(cfg['max_molecules']),
        del_a=float(cfg['del_a']),
        del_b=float(cfg['del_b']),
        del_max=int(cfg['del_max_len']),
        ins_a=float(cfg['ins_a']),
        ins_b=float(cfg['ins_b']),
        ins_max=int(cfg['ins_max_len']),
        mutation_model=mutation_model,
        mutation_params=mutation_params,
        run_id=cfg['run_id'],
        seed=int(cfg['seed'])
    )

    # Collect metadata before downsampling for output
    metadata_full = collect_molecule_metadata(final_mols, templates)
    logger.info(f"Pre-output metadata: {len(metadata_full['template_counts'])} templates represented")

    # Save output
    requested_output = int(cfg['sampled_molecules'])
    n_output = min(requested_output, len(final_mols))
    if n_output < requested_output:
        logger.warning(
            "Requested %s output molecules but only %s PCR molecules are available; writing all available molecules.",
            requested_output,
            len(final_mols),
        )
    rng = np.random.RandomState(cfg['seed'])
    indices = np.array(rng.choice(len(final_mols), size=n_output, replace=False))
    output_mols = [final_mols[i] for i in indices]

    # Collect metadata after downsampling
    metadata_output = collect_molecule_metadata(output_mols, templates)
    logger.info(f"Post-output metadata: {len(metadata_output['template_counts'])} templates represented")

    with open_maybe_gzip(cfg['output_molecules'], 'wt') as f:
        for i, mol in enumerate(output_mols):
            sequence = realize_molecule(mol, templates)

            rc = False
            if not cfg['no_orientation_shuffle']:
                # Reverse-complement half of the molecules
                rc = rng.rand() < 0.5
                if rc:
                    sequence = revcomp(sequence)

            # Include lineage info in molecule name
            name = \
                (f"mol_{i + 1}_template={mol.parent_template_id}"
                 f"_copies={mol.copy_count}"
                 f"_muts={mol.total_mutations}"
                 f"_recomb={mol.recombinant}"
                 f"_revcomp={rc}")
            f.write(f">{name}\n{sequence}\n")

    logger.info(f"Wrote {n_output} molecules to {cfg['output_molecules']}")

    # Save PCR history to HDF5 if requested
    if cfg.get('save_history', True):
        history_path = str(cfg['output_molecules']).replace('.fasta.gz', '.h5').replace('.fasta', '.h5')
        logger.info(f"Saving PCR history to {history_path}...")

        with PCRHistoryWriter(history_path) as writer:
            writer.save_molecules(output_mols, templates)

        logger.info(f"PCR history saved to {history_path}")

    # Return metadata for visualization
    return {
        'molecules_full': final_mols,
        'molecules_output': output_mols,
        'metadata_full': metadata_full,
        'metadata_output': metadata_output,
        'template_representation_per_cycle': template_counts
    }
