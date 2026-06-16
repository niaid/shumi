from typing import Dict


class Strand:
    def __init__(self, name: str, sequence: str,
                 insertion_segments: None | Dict = None):

        self.name = name
        self.sequence = sequence
        self.insertion_segments = insertion_segments
        self.length = None

    def __repr__(self):
        disp_seq = ''.join([
            self.sequence[:10],
            '...',
            self.sequence[-10:]
        ]) if len(self.sequence) > 25 else self.sequence
        return f"Strand(name={self.name}, sequence={disp_seq})"

    def get_length(self):
        if self.length is None:
            if self.insertion_segments is None:
                self.length = len(self.sequence) - self.sequence.count('-')
            else:
                self.length = len(self.sequence) - self.sequence.count('-') + \
                              sum(len(self.insertion_segments[i]) for i in self.insertion_segments)
        return self.length

    def get_sequence_with_insertions(self):

        if self.insertion_segments is None:
            return self.sequence

        full_sequence = ''
        for i, base in enumerate(self.sequence):
            if i in self.insertion_segments:
                full_sequence += self.insertion_segments[i]
            full_sequence += base

        return full_sequence

    def resolve_aligned_sequence(self, insertion_regions: None | Dict):
        if insertion_regions is None:
            return self.get_sequence_with_insertions()

        full_sequence = ''
        for i, base in enumerate(self.sequence):
            if i in insertion_regions:
                region_length = insertion_regions[i]
                if i in self.insertion_segments:
                    insertion_bases = self.insertion_segments[i] + '-' * (
                            region_length - len(self.insertion_segments[i]))
                else:
                    insertion_bases = '-' * region_length
                full_sequence += insertion_bases
            full_sequence += base

        return full_sequence
