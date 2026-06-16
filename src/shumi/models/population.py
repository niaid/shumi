from dataclasses import dataclass
from typing import List
import numpy as np


@dataclass(slots=True)
class HaplotypeMutation:
    hap_index: int  # 0-based index into haplotypes list
    position: int  # 0-based position along sequence
    ref_base: str  # base in the base_seq
    alt_base: str  # mutated base


@dataclass(slots=True)
class Population:
    haplotypes: List[str]
    abundances: np.ndarray


@dataclass(slots=True)
class RandomDirichletPopulation(Population):
    base_seq: str  # base haplotype sequence
    mutations: List[HaplotypeMutation]  # all mutations across all haplotypes


@dataclass(slots=True)
class ClonalPopulation(Population):
    base_seq: str


