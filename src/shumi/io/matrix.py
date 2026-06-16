"""
Mutation matrix parser for PCR simulation.

Parses JSON files defining base substitution probabilities.
"""

import json
import numpy as np
from pathlib import Path
from typing import Union

from ..libs.seqlib import BASES, BASE_TO_IDX
# BASES = ['A', 'C', 'G', 'T']
# BASE_TO_IDX = {'A': 0, 'C': 1, 'G': 2, 'T': 3}


class MutationMatrixError(Exception):
    """Raised when mutation matrix is invalid."""
    pass


def load_mutation_matrix(filepath: Union[str, Path]) -> np.ndarray:
    """
    Load mutation matrix from JSON file.

    Expected JSON format:
    {
      "description": "Optional description",
      "A": {"C": 0.15, "G": 0.60, "T": 0.25},
      "C": {"A": 0.20, "G": 0.30, "T": 0.50},
      "G": {"A": 0.55, "C": 0.25, "T": 0.20},
      "T": {"A": 0.30, "C": 0.50, "G": 0.20}
    }

    Each base maps to substitution probabilities for the other three bases.
    Probabilities should sum to 1.0 (within tolerance).

    Args:
        filepath: Path to JSON file

    Returns:
        4x4 numpy array where matrix[i,j] = P(base_i -> base_j | mutation)
        Diagonal elements are 0 (no self-substitution).

    Raises:
        MutationMatrixError: If matrix is invalid
        FileNotFoundError: If file doesn't exist
        json.JSONDecodeError: If JSON is malformed
    """
    filepath = Path(filepath)

    if not filepath.exists():
        raise FileNotFoundError(f"Mutation matrix file not found: {filepath}")

    with open(filepath, 'r') as f:
        data = json.load(f)

    # Initialize matrix
    matrix = np.zeros((4, 4), dtype=np.float64)

    # Parse probabilities
    for source_base in BASES:
        if source_base not in data:
            raise MutationMatrixError(
                f"Missing source base '{source_base}' in matrix")

        source_idx = BASE_TO_IDX[source_base]
        probs = data[source_base]

        if not isinstance(probs, dict):
            raise MutationMatrixError(
                f"Expected dict for '{source_base}', got {type(probs)}")

        # Check for self-substitution
        if source_base in probs:
            raise MutationMatrixError(
                f"Self-substitution not allowed: {source_base} -> {source_base}")

        # Parse target bases
        for target_base in BASES:
            if target_base == source_base:
                continue  # Diagonal stays 0

            if target_base not in probs:
                raise MutationMatrixError(
                    f"Missing target base '{target_base}' for source '{source_base}'")

            prob = probs[target_base]

            if not isinstance(prob, (int, float)):
                raise MutationMatrixError(
                    f"Invalid probability type for {source_base}->{target_base}: {type(prob)}")

            if prob < 0 or prob > 1:
                raise MutationMatrixError(
                    f"Probability out of range [0,1]: {source_base}->{target_base} = {prob}")

            target_idx = BASE_TO_IDX[target_base]
            matrix[source_idx, target_idx] = prob

    # Validate row sums (should be ~1.0)
    tolerance = 1e-6
    for i, base in enumerate(BASES):
        row_sum = matrix[i].sum()
        if abs(row_sum - 1.0) > tolerance:
            raise MutationMatrixError(
                f"Probabilities for '{base}' sum to {row_sum:.6f}, expected 1.0")

    return matrix


def text_matrix(matrix: np.ndarray, indent: int = 1, precision: int = 3) -> str:
    """
    Print mutation matrix in formatted table.

    Args:
        matrix: 4x4 numpy array
        indent: Number of tab characters to prepend to each line
        precision: Number of decimal places to display
    """

    tab = '\t' * indent

    text = "\n"
    # Header row
    spacer = ' ' * (2 + precision)
    text += f"{tab} {spacer}A{spacer}C{spacer}G{spacer}T\n"
    # text += f"{tab}  " + "─" * 26 + "\n"

    # Data rows
    for i, source_base in enumerate(BASES):
        row_str = f"{tab}{source_base} │"
        for j, target_base in enumerate(BASES):
            val = matrix[i, j]
            if i == j:
                row_str += "  " + '-' + " "*precision
            else:
                row_str += f" {val:.{precision}f}"
        text += row_str + "\n"

    # Footer
    text += f"{tab}Rows: source base → Columns: target base"

    return text
