"""
HDF5-based storage and query API for PCR molecule histories.
"""

import h5py
import numpy as np
from pathlib import Path
from typing import List, Dict, Optional, Tuple
from collections import Counter, defaultdict
import logging

from tqdm import tqdm

logger = logging.getLogger(__name__)


# =============================================================================
# Writer: Save PCR molecules to HDF5
# =============================================================================

class PCRHistoryWriter:
    """Write PCR molecule histories to HDF5 file."""

    def __init__(self, filepath: str | Path):
        self.filepath = Path(filepath)
        self.h5file = None

    def __enter__(self):
        self.h5file = h5py.File(self.filepath, 'w')
        return self

    def __exit__(self, exc_type, exc_val, exc_tb):
        if self.h5file:
            self.h5file.close()

    def save_templates(self, templates: Dict[str, str]):
        """Save template sequences."""
        template_group = self.h5file.create_group('templates')

        ids = list(templates.keys())
        seqs = [templates[tid] for tid in ids]

        # Store as variable-length strings
        dt = h5py.string_dtype(encoding='utf-8')
        template_group.create_dataset('ids', data=ids, dtype=dt)
        template_group.create_dataset('sequences', data=seqs, dtype=dt)

        logger.info(f"Saved {len(templates)} templates")

    def save_molecules(self, molecules: List, templates: Dict[str, str]):
        """
        Save molecule histories.

        Args:
            molecules: List of Molecule objects from PCR
            templates: Dictionary of template sequences
        """
        # Save templates first
        self.save_templates(templates)

        # Create molecules group
        mol_group = self.h5file.create_group('molecules')

        logger.info(f"Saving {len(molecules)} molecules...")

        with tqdm(total=len(molecules), leave=False) as pbar:
            for i, mol in enumerate(molecules):
                mol_name = f'mol_{i}'
                mol_subgroup = mol_group.create_group(mol_name)

                # Store molecule-level attributes
                mol_subgroup.attrs['parent_template_id'] = mol.parent_template_id
                mol_subgroup.attrs['copy_count'] = mol.copy_count
                mol_subgroup.attrs['total_mutations'] = mol.total_mutations

                # Store segments
                self._save_segments(mol_subgroup, mol.segments)
                pbar.update()

        logger.info(f"Saved {len(molecules)} molecules to {self.filepath}")

    def _save_segments(self, group: h5py.Group, segments: List):
        """Save segment information for a molecule."""
        n_segments = len(segments)

        # Use h5py string dtype for variable-length strings
        str_dtype = h5py.string_dtype(encoding='utf-8')

        # Segment metadata
        seg_data = np.zeros(n_segments, dtype=[
            ('start', 'i4'),
            ('end', 'i4'),
            ('template_id', str_dtype)
        ])

        for i, seg in enumerate(segments):
            seg_data[i] = (seg.start, seg.end, seg.template_id)

        group.create_dataset('segments', data=seg_data)

        # Store events for each segment
        events_group = group.create_group('events')

        # Use h5py string dtypes
        str_dtype_short = h5py.string_dtype(encoding='utf-8', length=1)
        str_dtype_long = h5py.string_dtype(encoding='utf-8', length=50)

        for i, seg in enumerate(segments):
            seg_events = events_group.create_group(f'seg_{i}')

            # Substitutions
            if seg.subs:
                subs_data = np.array(
                    [(e.position, e.base, e.cycle) for e in seg.subs],
                    dtype=[('position', 'i4'), ('base', str_dtype_short), ('cycle', 'i4')]
                )
                seg_events.create_dataset('substitutions', data=subs_data)

            # Deletions
            if seg.dels:
                dels_data = np.array(
                    [(e.position, e.length, e.cycle) for e in seg.dels],
                    dtype=[('position', 'i4'), ('length', 'i4'), ('cycle', 'i4')]
                )
                seg_events.create_dataset('deletions', data=dels_data)

            # Insertions
            if seg.ins:
                ins_data = np.array(
                    [(e.position, e.bases, e.cycle) for e in seg.ins],
                    dtype=[('position', 'i4'), ('bases', str_dtype_long), ('cycle', 'i4')]
                )
                seg_events.create_dataset('insertions', data=ins_data)


# =============================================================================
# Reader: Load and query PCR histories
# =============================================================================

class MoleculeHistory:
    """Represents a single molecule's history with reconstruction capabilities."""

    def __init__(self, mol_data: h5py.Group, templates: Dict[str, str]):
        self.parent_template_id = mol_data.attrs['parent_template_id']
        self.copy_count = mol_data.attrs['copy_count']
        self.total_mutations = mol_data.attrs['total_mutations']
        self.templates = templates

        # Load segments and events
        self.segments = []
        seg_data = mol_data['segments'][:]
        events_group = mol_data['events']

        for i, seg_info in enumerate(seg_data):
            seg_events_group = events_group[f'seg_{i}']

            # Load events
            subs = []
            dels = []
            ins = []

            if 'substitutions' in seg_events_group:
                for pos, base, cycle in seg_events_group['substitutions'][:]:
                    subs.append((int(pos), base, int(cycle)))

            if 'deletions' in seg_events_group:
                for pos, length, cycle in seg_events_group['deletions'][:]:
                    dels.append((int(pos), int(length), int(cycle)))

            if 'insertions' in seg_events_group:
                for pos, bases, cycle in seg_events_group['insertions'][:]:
                    ins.append((int(pos), bases, int(cycle)))

            self.segments.append({
                'start': int(seg_info['start']),
                'end': int(seg_info['end']),
                'template_id': seg_info['template_id'],
                'substitutions': subs,
                'deletions': dels,
                'insertions': ins,
            })

    def reconstruct_sequence(self) -> str:
        """Reconstruct the final sequence of this molecule."""
        parts = []
        for seg in self.segments:
            parts.append(self._reconstruct_segment(seg))
        return "".join(parts)

    def _reconstruct_segment(self, seg: Dict) -> str:
        """Reconstruct a single segment with events applied."""
        template_seq = self.templates[seg['template_id']]
        base_seq = list(template_seq[seg['start']:seg['end']])
        base_seq = [b for b in base_seq if b != '-']

        # Build position mapping
        aln_to_seq = {}
        seq_idx = 0
        for aln_pos in range(seg['start'], seg['end']):
            if template_seq[aln_pos] != '-':
                aln_to_seq[aln_pos] = seq_idx
                seq_idx += 1

        # Apply deletions (high to low)
        for pos, length, cycle in sorted(seg['deletions'], reverse=True):
            if pos in aln_to_seq:
                start_idx = aln_to_seq[pos]
                end_idx = start_idx + length
                del base_seq[start_idx:min(end_idx, len(base_seq))]

        # Rebuild mapping after deletions
        aln_to_seq = {}
        seq_idx = 0
        for aln_pos in range(seg['start'], seg['end']):
            if template_seq[aln_pos] != '-':
                deleted = any(pos <= aln_pos < pos + length
                              for pos, length, cycle in seg['deletions'])
                if not deleted and seq_idx < len(base_seq):
                    aln_to_seq[aln_pos] = seq_idx
                    seq_idx += 1

        # Apply substitutions
        for pos, base, cycle in seg['substitutions']:
            if pos in aln_to_seq:
                idx = aln_to_seq[pos]
                if 0 <= idx < len(base_seq):
                    base_seq[idx] = base

        # Apply insertions (high to low)
        for pos, bases, cycle in sorted(seg['insertions'], reverse=True):
            if pos in aln_to_seq:
                idx = aln_to_seq[pos] + 1
            elif pos < seg['start']:
                idx = 0
            else:
                idx = len(base_seq)
            base_seq[idx:idx] = list(bases)

        return "".join(base_seq)

    def get_mutations(self) -> List[Dict]:
        """Get all mutations with positions, types, and cycles."""
        mutations = []

        for seg_idx, seg in enumerate(self.segments):
            for pos, base, cycle in seg['substitutions']:
                # Decode bytes if necessary
                if isinstance(base, bytes):
                    base = base.decode('utf-8')
                mutations.append({
                    'type': 'substitution',
                    'position': pos,
                    'new_base': base,
                    'cycle': cycle,
                    'segment': seg_idx,
                    'template_id': seg['template_id']
                })

            for pos, length, cycle in seg['deletions']:
                mutations.append({
                    'type': 'deletion',
                    'position': pos,
                    'length': length,
                    'cycle': cycle,
                    'segment': seg_idx,
                    'template_id': seg['template_id']
                })

            for pos, bases, cycle in seg['insertions']:
                # Decode bytes if necessary
                if isinstance(bases, bytes):
                    bases = bases.decode('utf-8')
                mutations.append({
                    'type': 'insertion',
                    'position': pos,
                    'bases': bases,
                    'cycle': cycle,
                    'segment': seg_idx,
                    'template_id': seg['template_id']
                })

        return mutations


class UMIFamily:
    """Analyze all molecules derived from the same parent template."""

    def __init__(self, parent_template_id: str, molecules: List[MoleculeHistory]):
        self.parent_template_id = parent_template_id
        self.molecules = molecules

    def get_variant_frequencies(self) -> Dict[str, int]:
        """Get frequency of each unique sequence variant."""
        sequences = Counter()
        for mol in self.molecules:
            seq = mol.reconstruct_sequence()
            sequences[seq] += 1
        return dict(sequences)

    def get_mutation_spectrum(self) -> Dict[str, int]:
        """Get counts of each mutation type."""
        spectrum = Counter()

        for mol in self.molecules:
            for mut in mol.get_mutations():
                if mut['type'] == 'substitution':
                    key = f"{mut['position']}:{mut['new_base']}"
                elif mut['type'] == 'deletion':
                    key = f"{mut['position']}:del{mut['length']}"
                else:  # insertion
                    key = f"{mut['position']}:ins{mut['bases']}"
                spectrum[key] += 1

        return dict(spectrum)

    def get_mutation_positions(self) -> Dict[int, List[Dict]]:
        """Get all mutations organized by position."""
        by_position = defaultdict(list)

        for mol in self.molecules:
            for mut in mol.get_mutations():
                by_position[mut['position']].append(mut)

        return dict(by_position)

    def get_consensus(self) -> str:
        """Get most common sequence variant."""
        variants = self.get_variant_frequencies()
        if not variants:
            return ""
        return max(variants.items(), key=lambda x: x[1])[0]

    def size(self) -> int:
        """Number of molecules in this family."""
        return len(self.molecules)

    def get_mutation_timeline(self) -> Dict[int, List[Dict]]:
        """Get mutations organized by cycle."""
        by_cycle = defaultdict(list)

        for mol in self.molecules:
            for mut in mol.get_mutations():
                by_cycle[mut['cycle']].append(mut)

        return dict(by_cycle)

    def build_mutation_tree(self) -> Dict[str, Dict]:
        """
        Builds a tree structure based on mutation accumulation, with corrected
        logic for establishing parent-child relationships.
        """
        molecule_signatures = []
        for mol in self.molecules:
            muts = mol.get_mutations()
            sig_parts = []
            for m in muts:
                if m['type'] == 'substitution':
                    sig_parts.append(('sub', m['position'], m['new_base'], m['cycle']))
                elif m['type'] == 'deletion':
                    sig_parts.append(('del', m['position'], m['length'], m['cycle']))
                elif m['type'] == 'insertion':
                    bases = m['bases']
                    if isinstance(bases, bytes): bases = bases.decode('utf-8')
                    sig_parts.append(('ins', m['position'], bases, m['cycle']))
            molecule_signatures.append(frozenset(sig_parts))

        sig_counts = Counter(molecule_signatures)
        tree = {}
        for sig, count in sig_counts.items():
            max_cycle = max((part[3] for part in sig), default=0) if sig else 0
            tree[sig] = {'mutations': sig, 'cycle': max_cycle, 'count': count, 'children': []}

        # --- CORRECTED PARENT-CHILD LOGIC ---
        signatures_sorted = sorted(tree.keys(), key=len)
        for i, child_sig in enumerate(signatures_sorted):
            potential_parents = []
            for parent_sig in signatures_sorted[:i]:
                if parent_sig.issubset(child_sig):
                    # Find the cycle of the newest mutations in the potential parent
                    parent_max_cycle = tree[parent_sig]['cycle']

                    # Find the minimum cycle of the *new* mutations in the child
                    new_muts = child_sig - parent_sig
                    if not new_muts: continue
                    child_min_new_cycle = min(m[3] for m in new_muts)

                    # CRUCIAL CHECK: The new mutations must appear in a later cycle
                    # than all mutations in the parent.
                    if child_min_new_cycle > parent_max_cycle:
                        potential_parents.append(parent_sig)

            # Find the most direct parent (the one with the most mutations)
            if potential_parents:
                best_parent_sig = max(potential_parents, key=len)
                tree[best_parent_sig]['children'].append(child_sig)

        return tree

    def get_mutation_lineages(self) -> List[List[Dict]]:
        """
        Get all distinct mutation lineages (paths from template to final molecules).

        Returns list of lineages, where each lineage is a list of mutations
        sorted by cycle.
        """
        lineages = []

        for mol in self.molecules:
            muts = mol.get_mutations()
            # Sort mutations by cycle
            sorted_muts = sorted(muts, key=lambda m: m['cycle'])
            lineages.append(sorted_muts)

        return lineages

    def print_mutation_tree(self, tree: Dict = None):
        """
        Print a human-readable representation of the mutation tree.

        Args:
            tree: Optional tree dict from build_mutation_tree(). If None, builds it.
        """
        if tree is None:
            tree = self.build_mutation_tree()

        if not tree:
            print("No mutations in this family")
            return

        def format_mutation(mut_tuple):
            """Format a mutation tuple for display."""
            mut_type = mut_tuple[0]
            if mut_type == 'sub':
                return f"Sub@{mut_tuple[1]}→{mut_tuple[2]} (cycle {mut_tuple[3]})"
            elif mut_type == 'del':
                return f"Del@{mut_tuple[1]} len={mut_tuple[2]} (cycle {mut_tuple[3]})"
            elif mut_type == 'ins':
                bases = mut_tuple[2][:10] + '...' if len(mut_tuple[2]) > 10 else mut_tuple[2]
                return f"Ins@{mut_tuple[1]} {bases} (cycle {mut_tuple[3]})"
            return str(mut_tuple)

        def print_node(sig, indent=0):
            """Recursively print tree nodes."""
            node = tree[sig]
            prefix = "  " * indent

            if not sig:  # Root
                print(f"{prefix}ROOT (template, n={node['count']})")
            else:
                print(f"{prefix}├─ Variant (max cycle={node['cycle']}, n={node['count']}):")
                for mut in sorted(sig, key=lambda x: x[3]):  # Sort by cycle
                    print(f"{prefix}│  • {format_mutation(mut)}")

            # Print children
            for child_sig in node['children']:
                print_node(child_sig, indent + 1)

        print(f"\nMutation Tree for {self.parent_template_id}")
        print(f"Total molecules: {self.size()}")
        print("=" * 60)

        # Find roots (nodes with no parents)
        all_children = set()
        for node in tree.values():
            all_children.update(node['children'])

        roots = [sig for sig in tree.keys() if sig not in all_children]

        if not roots:
            print("Warning: No clear root found (circular relationships?)")
            # Fallback for complex trees: start with the empty (template) signature if it exists
            empty_sig = frozenset()
            if empty_sig in tree:
                roots = [empty_sig]
            else:
                roots = [min(tree.keys(), key=len)] # Use smallest signature as last resort

        for root in roots:
            print_node(root)

    def get_cycle_summary(self) -> Dict[int, Dict]:
        """
        Get summary of mutations at each cycle.

        Returns dict mapping cycle -> {'count': int, 'mutations': list}
        """
        timeline = self.get_mutation_timeline()
        summary = {}

        for cycle, muts in timeline.items():
            mut_types = Counter(m['type'] for m in muts)
            summary[cycle] = {
                'count': len(muts),
                'by_type': dict(mut_types),
                'mutations': muts
            }

        return summary

    def print_mutations_by_cycle(self, max_cycle=None):
        """Print unique mutation events organized by cycle."""

        # Collect unique mutations (by position, type, and cycle)
        unique_mutations = set()

        for mol in self.molecules:
            muts = mol.get_mutations()
            for m in muts:
                # Create unique key for each mutation event
                if m['type'] == 'substitution':
                    key = ('sub', m['position'], m['new_base'], m['cycle'])
                elif m['type'] == 'deletion':
                    key = ('del', m['position'], m['length'], m['cycle'])
                else:  # insertion
                    key = ('ins', m['position'], m['bases'], m['cycle'])
                unique_mutations.add(key)

        # Organize by cycle
        by_cycle = defaultdict(list)
        for mut in unique_mutations:
            cycle = mut[3]
            by_cycle[cycle].append(mut)

        print(f"\nUnique Mutation Events by Cycle for {self.parent_template_id}")
        print(f"Total molecules: {self.size()}")
        print(f"Total unique mutations: {len(unique_mutations)}")
        print("=" * 80)

        for cycle in sorted(by_cycle.keys()):
            if max_cycle and cycle > max_cycle:
                break
            muts = by_cycle[cycle]
            print(f"\nCycle {cycle}: {len(muts)} unique mutation(s)")
            print("-" * 40)

            # Group by type
            by_type = defaultdict(list)
            for m in muts:
                by_type[m[0]].append(m)

            if 'sub' in by_type:
                print(f"  Substitutions:")
                for m in sorted(by_type['sub'], key=lambda x: x[1]):
                    print(f"    • Position {m[1]} → {m[2]}")

            if 'del' in by_type:
                print(f"  Deletions:")
                for m in sorted(by_type['del'], key=lambda x: x[1]):
                    print(f"    • Position {m[1]}, length {m[2]}")

            if 'ins' in by_type:
                print(f"  Insertions:")
                for m in sorted(by_type['ins'], key=lambda x: x[1]):
                    bases = m[2][:20] + '...' if len(m[2]) > 20 else m[2]
                    print(f"    • Position {m[1]}, bases: {bases}")

    # =========================================================================
    # MODIFIED PLOTTING FUNCTION
    # =========================================================================
    def plot_mutation_tree_graph(self, output_path: str = None):
        """
        Create a graph showing mutation tree with cycles as y-axis.

        - Parent-to-child connections are shown with grey lines.
        - Linked mutations (occurring in the same molecule/cycle) are connected
          to a central point with thicker black lines.
        - Connections from the original template (cycle 0) are omitted for clarity.
        """
        import matplotlib.pyplot as plt
        import matplotlib.patches as mpatches

        tree = self.build_mutation_tree()
        if not tree:
            print("No mutation data to plot.")
            return

        fig, ax = plt.subplots(figsize=(14, 10))

        # --- 1. Position all unique mutation nodes ---
        all_mutations = set()
        for sig in tree.keys():
            all_mutations.update(sig)

        mut_positions = {mut: {'x': mut[1], 'y': mut[3]} for mut in all_mutations}

        if not mut_positions:
            print("No mutations found to plot.")
            return

        colors = {'sub': 'royalblue', 'del': 'crimson', 'ins': 'forestgreen'}

        # --- 2. Plot mutation nodes ---
        for mut, coords in mut_positions.items():
            mut_type = mut[0]
            color = colors.get(mut_type, 'gray')
            # Node size is proportional to the number of final molecules that have this mutation
            size = sum(tree[sig]['count'] for sig in tree if mut in sig)
            ax.scatter(coords['x'], coords['y'], c=color, s=size / 5, alpha=0.8,
                       edgecolors='black', linewidths=0.5, zorder=3)

        # --- 3. Draw edges with new styling rules ---
        for parent_sig, node_info in tree.items():
            # Only draw lines for mutations that have a parent in the tree.
            if not parent_sig:
                continue

            for child_sig in node_info['children']:
                new_muts = child_sig - parent_sig
                if not new_muts:
                    continue

                new_muts_by_cycle = defaultdict(list)
                for m in new_muts:
                    new_muts_by_cycle[m[3]].append(m)

                for cycle, linked_muts in new_muts_by_cycle.items():
                    # Calculate the centroid for the group of linked mutations
                    centroid_x = np.mean([mut_positions[m]['x'] for m in linked_muts])
                    centroid_y = cycle

                    # The parent is the most recent mutation in the parent signature.
                    parent_mut = max(parent_sig, key=lambda m: m[3])
                    parent_pos = mut_positions[parent_mut]

                    # Draw parent-to-child line (GREY)
                    ax.plot([parent_pos['x'], centroid_x], [parent_pos['y'], centroid_y],
                            color='grey', alpha=0.7, linewidth=1.0, zorder=1)

                    # For linked mutations, draw spokes from the centroid (BLACK and THICKER)
                    if len(linked_muts) > 1:
                        for mut in linked_muts:
                            mut_pos = mut_positions[mut]
                            ax.plot([centroid_x, mut_pos['x']], [centroid_y, mut_pos['y']],
                                    color='black', alpha=0.8, linewidth=1.5, zorder=2)

        # --- 4. Final plot formatting ---
        max_cycle = max((mut[3] for mut in all_mutations), default=20) if all_mutations else 20
        ax.set_xlabel('Genomic Position', fontsize=12)
        ax.set_ylabel('PCR Cycle', fontsize=12)
        ax.set_yticks(np.arange(0, max_cycle + 2))
        ax.set_ylim((-0.5, max_cycle + 1.5))
        ax.set_title(f'Mutation Phylogeny: {self.parent_template_id}', fontsize=14, pad=20)
        ax.grid(alpha=0.3, axis='y', linestyle='--')
        ax.spines['top'].set_visible(False)
        ax.spines['right'].set_visible(False)

        legend_elements = [
            mpatches.Patch(color=colors['sub'], label='Substitution'),
            mpatches.Patch(color=colors['del'], label='Deletion'),
            mpatches.Patch(color=colors['ins'], label='Insertion'),
        ]
        ax.legend(handles=legend_elements, loc='upper left')

        plt.tight_layout()

        if output_path:
            plt.savefig(output_path, dpi=300, bbox_inches='tight')
            print(f"Saved mutation tree graph to {output_path}")
        else:
            plt.show()

        plt.close()

    # =========================================================================

    def plot_variant_frequency_by_position(self, output_path: str = None,
                                           window_size: int = 100):
        """
        Plot variant frequency across genomic positions.

        Shows how many different alleles exist at each position.

        Args:
            output_path: Path to save figure
            window_size: Window for smoothing variant counts
        """
        import matplotlib.pyplot as plt

        # Get all mutations across all molecules
        all_positions = defaultdict(set)  # position -> set of variants at that position

        for mol in self.molecules:
            muts = mol.get_mutations()
            for m in muts:
                pos = m['position']
                if m['type'] == 'substitution':
                    variant = f"{m['new_base']}"
                elif m['type'] == 'deletion':
                    variant = f"del{m['length']}"
                else:  # insertion
                    variant = f"ins{len(m['bases'])}"

                all_positions[pos].add(variant)

        if not all_positions:
            print("No mutations to plot")
            return

        # Create position-based frequency plot
        positions = sorted(all_positions.keys())
        variant_counts = [len(all_positions[p]) for p in positions]

        fig, ax = plt.subplots(figsize=(14, 6))

        ax.scatter(positions, variant_counts, alpha=0.6, s=30,
                   c='steelblue', edgecolors='none')

        # Optional: add smoothed line
        if len(positions) > window_size:
            from scipy.ndimage import uniform_filter1d
            smoothed = uniform_filter1d(variant_counts, size=window_size, mode='nearest')
            ax.plot(positions, smoothed, 'r-', linewidth=2, alpha=0.7,
                    label=f'Smoothed (window={window_size})')
            ax.legend()

        ax.set_xlabel('Genomic Position', fontsize=12)
        ax.set_ylabel('Number of Variant Alleles', fontsize=12)
        ax.set_title(f'Variant Frequency Across Genome: {self.parent_template_id}',
                     fontsize=14)
        ax.grid(alpha=0.3, axis='y')

        # Add statistics
        max_variants = max(variant_counts)
        mean_variants = np.mean(variant_counts)
        stats_text = f'Max variants: {max_variants}\nMean: {mean_variants:.2f}\nPositions with variants: {len(positions)}'
        ax.text(0.02, 0.98, stats_text, transform=ax.transAxes,
                verticalalignment='top',
                bbox=dict(boxstyle='round', facecolor='wheat', alpha=0.5))

        plt.tight_layout()

        if output_path:
            plt.savefig(output_path, dpi=300)
            print(f"Saved variant frequency plot to {output_path}")
        else:
            plt.show()

        plt.close()


class PCRHistoryReader:
    """Read and query PCR molecule histories from HDF5."""

    def __init__(self, filepath: str | Path):
        self.filepath = Path(filepath)
        self.h5file = h5py.File(filepath, 'r')

        # Load templates
        self.templates = {}
        template_group = self.h5file['templates']
        ids = template_group['ids'][:]
        seqs = template_group['sequences'][:]
        for tid, seq in zip(ids, seqs):
            # Ensure templates are strings, not bytes
            if isinstance(tid, bytes): tid = tid.decode('utf-8')
            if isinstance(seq, bytes): seq = seq.decode('utf-8')
            self.templates[tid] = seq

        logger.info(f"Loaded PCR history with {len(self.templates)} templates")

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc_val, exc_tb):
        self.close()

    def close(self):
        """Close the HDF5 file."""
        if self.h5file:
            self.h5file.close()

    def get_molecule(self, mol_id: str) -> MoleculeHistory:
        """Get a specific molecule by ID."""
        mol_group = self.h5file['molecules'][mol_id]
        return MoleculeHistory(mol_group, self.templates)

    def get_all_molecule_ids(self) -> List[str]:
        """Get list of all molecule IDs."""
        return list(self.h5file['molecules'].keys())

    def get_molecules_by_template(self, template_id: str) -> List[MoleculeHistory]:
        """Get all molecules derived from a specific template."""
        molecules = []

        for mol_id in self.h5file['molecules'].keys():
            mol_group = self.h5file['molecules'][mol_id]
            parent_template_id = mol_group.attrs['parent_template_id']
            if isinstance(parent_template_id, bytes):
                parent_template_id = parent_template_id.decode('utf-8')

            if parent_template_id == template_id:
                molecules.append(MoleculeHistory(mol_group, self.templates))

        return molecules

    def get_umi_family(self, template_id: str) -> UMIFamily:
        """Get UMI family for a specific template."""
        molecules = self.get_molecules_by_template(template_id)
        return UMIFamily(template_id, molecules)

    def get_all_umi_families(self) -> Dict[str, UMIFamily]:
        """Get all UMI families."""
        families = {}
        template_to_molecules = defaultdict(list)

        # Group molecules by parent template
        pbar = tqdm(self.h5file['molecules'].keys(), desc="Loading molecules")
        for mol_id in pbar:
            mol_group = self.h5file['molecules'][mol_id]
            parent = mol_group.attrs['parent_template_id']
            if isinstance(parent, bytes): parent = parent.decode('utf-8')

            mol = MoleculeHistory(mol_group, self.templates)
            template_to_molecules[parent].append(mol)

        # Create UMIFamily objects
        for template_id, molecules in template_to_molecules.items():
            families[template_id] = UMIFamily(template_id, molecules)

        return families

    def filter_molecules(self, min_mutations: Optional[int] = None,
                         max_mutations: Optional[int] = None,
                         min_copies: Optional[int] = None,
                         max_copies: Optional[int] = None) -> List[MoleculeHistory]:
        """Filter molecules by criteria."""
        filtered = []

        for mol_id in self.h5file['molecules'].keys():
            mol_group = self.h5file['molecules'][mol_id]

            n_muts = mol_group.attrs['total_mutations']
            n_copies = mol_group.attrs['copy_count']

            # Apply filters
            if min_mutations is not None and n_muts < min_mutations:
                continue
            if max_mutations is not None and n_muts > max_mutations:
                continue
            if min_copies is not None and n_copies < min_copies:
                continue
            if max_copies is not None and n_copies > max_copies:
                continue

            filtered.append(MoleculeHistory(mol_group, self.templates))

        return filtered

    def export_to_fasta(self, output_path: str | Path,
                        molecule_ids: Optional[List[str]] = None):
        """Export molecules to FASTA file."""
        if molecule_ids is None:
            molecule_ids = self.get_all_molecule_ids()

        with open(output_path, 'w') as f:
            for mol_id in molecule_ids:
                mol = self.get_molecule(mol_id)
                seq = mol.reconstruct_sequence()
                header = (f">{mol_id} parent={mol.parent_template_id} "
                          f"copies={mol.copy_count} muts={mol.total_mutations}")
                f.write(f"{header}\n{seq}\n")

        logger.info(f"Exported {len(molecule_ids)} molecules to {output_path}")

    def get_summary_statistics(self) -> Dict:
        """Get overall statistics about the PCR history."""
        n_molecules = len(self.h5file['molecules'])
        if n_molecules == 0:
            return {'n_molecules': 0}

        copy_counts = []
        mutation_counts = []
        template_counts = Counter()

        for mol_id in self.h5file['molecules'].keys():
            mol_group = self.h5file['molecules'][mol_id]
            copy_counts.append(mol_group.attrs['copy_count'])
            mutation_counts.append(mol_group.attrs['total_mutations'])

            parent_id = mol_group.attrs['parent_template_id']
            if isinstance(parent_id, bytes): parent_id = parent_id.decode('utf-8')
            template_counts[parent_id] += 1

        return {
            'n_molecules': n_molecules,
            'n_templates': len(self.templates),
            'n_represented_templates': len(template_counts),
            'mean_copies': np.mean(copy_counts) if copy_counts else 0,
            'mean_mutations': np.mean(mutation_counts) if mutation_counts else 0,
            'template_representation': dict(template_counts)
        }
