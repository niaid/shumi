import random
import logging

import numpy as np
from typing import Tuple, List
from ..libs.seqlib import mut_opts, sample_primer, BASES, BASE_TO_IDX
from ..io.matrix import load_mutation_matrix, text_matrix


logger = logging.getLogger(__name__)


class MutationModel:
    """Base class for mutation models."""

    def sample_mutation(self, original_base: str) -> str:
        """Return a mutated base given the original."""
        raise NotImplementedError


class UniformMutationModel(MutationModel):
    """Uniform mutation: equal probability to all other bases."""

    def sample_mutation(self, original_base: str) -> str:
        choices = mut_opts[original_base]
        return random.choice(choices)


class TransitionTransversionModel(MutationModel):
    """
    Mutation model with transition/transversion bias.

    Transitions: A<->G, C<->T
    Transversions: purines<->pyrimidines
    """

    TRANSITIONS = {
        'A': 'G',
        'G': 'A',
        'C': 'T',
        'T': 'C'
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

    def sample_mutation(self, original_base: str) -> str:
        if random.random() < self.p_transition:
            # Transition
            return self.TRANSITIONS[original_base]
        else:
            # Transversion
            return random.choice(self.TRANSVERSIONS[original_base])


class MatrixMutationModel(MutationModel):
    """
    General mutation model with arbitrary substitution matrix.
    Matrix[i,j] = P(base_i -> base_j | mutation occurs)
    """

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

    def sample_mutation(self, original_base: str) -> str:
        idx = BASE_TO_IDX[original_base]
        r = random.random()
        # Find which base we mutate to
        for j, cumprob in enumerate(self.cumsum[idx]):
            if r <= cumprob:
                return BASES[j]
        return BASES[-1]  # Fallback


class BetaBinomialLengthModel:
    def __init__(self, alpha, beta, max_len):
        self.alpha = float(alpha)
        self.beta = float(beta)
        self.max_len = int(max_len)

    def __repr__(self):
        return f"BetaBinomialLengthModel(n={self.max_len}, alpha={self.alpha}, beta={self.beta})"

    def sample_length(self):
        return np.random.binomial(n=self.max_len - 1, p=np.random.beta(self.alpha, self.beta)) + 1


class TranscriptionErrorModel:
    def __init__(self,
                 substitution_rate,
                 substitution_kappa,
                 substitution_matrix_fp,
                 insertion_model,
                 deletion_model):

        self.substitution_rate = float(substitution_rate)

        if substitution_kappa is not None:
            substitution_kappa = float(substitution_kappa)


        logger.info(f"Transcription mutation parameters: error_rate={substitution_rate}")

        if substitution_matrix_fp is not None:
            logger.info("Using matrix model of mutations")
            matrix = load_mutation_matrix(substitution_matrix_fp)
            self.mutation_model = MatrixMutationModel(matrix=matrix)
            logger.info(f"Transcription mutation matrix: {substitution_matrix_fp}{text_matrix(matrix)}")

        elif (substitution_kappa is not None) and (substitution_kappa != 1.0):
            logger.info("Using kappa model of mutations")
            self.mutation_model = TransitionTransversionModel(kappa=substitution_kappa)
            logger.info(f"Transcription mutation kappa: {substitution_kappa}")

        else:
            logger.info("Using uniform model of mutations")
            self.mutation_model = UniformMutationModel()

        self.insertion_rate = float(insertion_model[0])
        self.insertion_length_model = BetaBinomialLengthModel(alpha=insertion_model[1],
                                                              beta=insertion_model[2],
                                                              max_len=insertion_model[3])
        logger.info("Transcription insertion rate: {}".format(self.insertion_rate))
        logger.info("Transcription insertion parameters: {}".format(self.insertion_length_model))

        self.deletion_rate = float(deletion_model[0])
        self.deletion_length_model = BetaBinomialLengthModel(alpha=deletion_model[1],
                                                             beta=deletion_model[2],
                                                             max_len=deletion_model[3])
        logger.info("Transcription deletion rate: {}".format(self.deletion_rate))
        logger.info("Transcription deletion parameters: {}".format(self.deletion_length_model))

    def do_rt_umi(self, seq: str, rtp: str, umi: str | None = None) -> Tuple[str, str, dict, List]:

        mutations = []

        # Sample deletions first
        deletion_count = np.random.binomial(n=len(seq), p=self.deletion_rate)
        deletion_positions = np.random.choice(len(seq), size=deletion_count, replace=False)

        # Confirm deletions occur on non-gap bases and that lengths are possible
        for deletion_pos in deletion_positions:
            if seq[deletion_pos] != '-':

                # Sample deletion length (number of actual bases deleted)
                del_length = self.deletion_length_model.sample_length()

                # Confirm how many coordinates we need to consider to delete
                # appropriate number of bases (some coordinates may already be gaps)
                del_length_mask = del_length
                bases_deleted = 1
                cursor = deletion_pos
                while bases_deleted < del_length:
                    cursor -= 1
                    if cursor < 1:
                        break
                    if seq[cursor] == '-':
                        del_length_mask += 1
                    else:
                        bases_deleted += 1

                if bases_deleted == del_length:
                    mutations.append((int(deletion_pos), 'deletion', del_length))
                    seq = seq[:deletion_pos - del_length_mask + 1] + '-' * del_length_mask + seq[deletion_pos+1:]
                else:
                    # Skip deletion as it is not compatible with the position sampled
                    continue

        mut_count = np.random.binomial(n=len(seq), p=self.substitution_rate)

        mut_positions = np.random.choice(len(seq), size=mut_count, replace=False)
        mut_positions = {int(i) for i in mut_positions if seq[i] != '-'}

        new_seq = ''
        for i in range(len(seq)):
            if i in mut_positions:
                new_base = self.mutation_model.sample_mutation(seq[i])
                # print(new_base)
                new_seq += new_base
                # print(i, seq[i], new_base)
                mutations.append((i, 'snv', f'{seq[i]}>{new_base}'))
            else:
                new_seq += seq[i]

        # Lastly, simulate insertions
        insertion_count = np.random.binomial(n=len(seq), p=self.insertion_rate)
        insertion_positions = np.random.choice(len(seq), size=insertion_count, replace=False)
        insertion_positions = {int(i) for i in insertion_positions if new_seq[i] != '-'}

        insertion_segments = dict()
        for position in insertion_positions:
            insertion_length = self.insertion_length_model.sample_length()
            bases = ''.join(random.choices(BASES, k=insertion_length))
            mutations.append((position, 'insertion', bases))
            insertion_segments[position] = bases

        primer, sampled_umi = sample_primer(rtp, umi.split("-") if umi is not None else None)
        return sampled_umi, new_seq + primer, insertion_segments, mutations

    def do_sss_umi(self, seq: str, sssfp: str, umi: str | None = None) -> Tuple[str, str, dict, List]:

        mutations = []

        # Sample deletions first
        deletion_count = np.random.binomial(n=len(seq), p=self.deletion_rate)
        deletion_positions = np.random.choice(len(seq), size=deletion_count, replace=False)

        # Confirm deletions occur on non-gap bases and that lengths are possible
        for deletion_pos in deletion_positions:
            if seq[deletion_pos] != '-':

                # Sample deletion length (number of actual bases deleted)
                del_length = self.deletion_length_model.sample_length()

                # Confirm how many coordinates we need to consider to delete
                # appropriate number of bases (some coordinates may already be gaps)
                del_length_mask = del_length
                bases_deleted = 1
                cursor = deletion_pos
                while bases_deleted < del_length:
                    cursor -= 1
                    if cursor < 1:
                        break
                    if seq[cursor] == '-':
                        del_length_mask += 1
                    else:
                        bases_deleted += 1

                if bases_deleted == del_length:
                    mutations.append((int(deletion_pos), 'deletion', del_length))
                    seq = seq[:deletion_pos - del_length_mask + 1] + '-' * del_length_mask + seq[deletion_pos + 1:]
                else:
                    # Skip deletion as it is not compatible with the position sampled
                    continue

        mut_count = np.random.binomial(n=len(seq), p=self.substitution_rate)

        mut_positions = np.random.choice(len(seq), size=mut_count, replace=False)
        mut_positions = {int(i) for i in mut_positions if seq[i] != '-'}

        new_seq = ''
        for i in range(len(seq)):
            if i in mut_positions:
                new_base = self.mutation_model.sample_mutation(seq[i])
                # print(new_base)
                new_seq += new_base
                # print(i, seq[i], new_base)
                mutations.append((i, 'snv', f'{seq[i]}>{new_base}'))
            else:
                new_seq += seq[i]

        # Lastly, simulate insertions
        insertion_count = np.random.binomial(n=len(seq), p=self.insertion_rate)
        insertion_positions = np.random.choice(len(seq), size=insertion_count, replace=False)
        insertion_positions = {int(i) for i in insertion_positions if new_seq[i] != '-'}

        insertion_segments = dict()
        for position in insertion_positions:
            insertion_length = self.insertion_length_model.sample_length()
            bases = ''.join(random.choices(BASES, k=insertion_length))
            mutations.append((position, 'insertion', bases))
            insertion_segments[position] = bases

        primer, sampled_umi = sample_primer(sssfp, umi.split("-") if umi is not None else None)
        return sampled_umi, primer + new_seq, insertion_segments, mutations


# class PCRErrorModel(TranscriptionErrorModel):
#     def __init__(self, substitution_rate=1e-4, copying_efficiency=0.95):
#         super().__init__(substitution_rate)
#         self.copying_efficiency = copying_efficiency
