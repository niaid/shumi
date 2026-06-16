import random
import re

BASES = ['A', 'C', 'G', 'T']
BASES_RNA = ['A', 'C', 'G', 'U']
CHARACTERS_DNA = ['A', 'C', 'G', 'T', '-']
CHARACTERS_RNA = ['A', 'C', 'G', 'U', '-']
BASE_TO_IDX = {'A': 0, 'C': 1, 'G': 2, 'T': 3}

iupac_ambiguous_to_unambiguous = {
    'A': ['A'],
    'C': ['C'],
    'G': ['G'],
    'T': ['T'],
    'U': ['U'],
    'R': ['A', 'G'],
    'Y': ['C', 'T'],
    'S': ['G', 'C'],
    'W': ['A', 'T'],
    'K': ['G', 'T'],
    'M': ['A', 'C'],
    'B': ['C', 'G', 'T'],
    'D': ['A', 'G', 'T'],
    'H': ['A', 'C', 'T'],
    'V': ['A', 'C', 'G'],
    'N': ['A', 'C', 'G', 'T'],
    '-': ['-']  # Handle gaps
}

iupac_ambiguous_to_unambiguous_exclude_n = {
    'N': ['N'],
    'A': ['A'],
    'C': ['C'],
    'G': ['G'],
    'T': ['T'],
    'U': ['U'],
    'R': ['A', 'G'],
    'Y': ['C', 'T'],
    'S': ['G', 'C'],
    'W': ['A', 'T'],
    'K': ['G', 'T'],
    'M': ['A', 'C'],
    'B': ['C', 'G', 'T'],
    'D': ['A', 'G', 'T'],
    'H': ['A', 'C', 'T'],
    'V': ['A', 'C', 'G'],
    '-': ['-']  # Handle gaps
}

# Possible mutations for each source base
mut_opts = {
    'A': ['C', 'G', 'T'],
    'C': ['A', 'G', 'T'],
    'G': ['A', 'C', 'T'],
    'T': ['A', 'C', 'G'],
    '-': ['-']
}

PRIMER_REPEAT_PATTERN = re.compile(r'\(([A-Za-z-])\)(\d+)')


def _normalize_primer_symbol(symbol):
    symbol = symbol.upper()
    if symbol not in iupac_ambiguous_to_unambiguous_exclude_n:
        raise ValueError(f'Unsupported primer schema symbol: {symbol}')
    return symbol


def _get_schema_choices(symbol):
    return iupac_ambiguous_to_unambiguous[symbol]


def parse_primer_schema(primer):
    tokens = []
    i = 0
    primer = primer.strip().upper()
    in_umi = False
    has_explicit_umi_block = False

    while i < len(primer):
        if primer[i] == '[':
            if in_umi:
                raise ValueError(f'Nested UMI block is not allowed in primer schema: {primer}')
            in_umi = True
            has_explicit_umi_block = True
            i += 1
            continue

        if primer[i] == ']':
            if not in_umi:
                raise ValueError(f'Unexpected closing UMI block marker in primer schema: {primer}')
            in_umi = False
            i += 1
            continue

        if primer[i] == '(':
            match = PRIMER_REPEAT_PATTERN.match(primer, i)
            if match is None:
                raise ValueError(
                    f'Invalid grouped primer token starting at position {i + 1}: {primer[i:]}'
                )

            symbol = _normalize_primer_symbol(match.group(1))
            repeat_count = int(match.group(2))
            if repeat_count < 1:
                raise ValueError(f'Grouped primer token repeat count must be >= 1: {match.group(0)}')

            tokens.append({
                'symbol': symbol,
                'repeat_count': repeat_count,
                'homopolymer': True,
                'in_umi': in_umi,
            })
            i = match.end()
            continue

        symbol = _normalize_primer_symbol(primer[i])
        tokens.append({
            'symbol': symbol,
            'repeat_count': 1,
            'homopolymer': False,
            'in_umi': in_umi,
        })
        i += 1

    if in_umi:
        raise ValueError(f'Unclosed UMI block in primer schema: {primer}')

    if not has_explicit_umi_block:
        for token in tokens:
            token['in_umi'] = True

    return tokens


def validate_primer_schema(primer):
    tokens = parse_primer_schema(primer)
    if not any(token['in_umi'] and len(_get_schema_choices(token['symbol'])) > 1 for token in tokens):
        raise ValueError(f'No UMI region found in UMI primer schema: {primer}')
    return tokens


def _sample_primer_token(token):
    choices = _get_schema_choices(token['symbol'])

    if token['homopolymer']:
        base = random.choice(choices)
        sampled = base * token['repeat_count']
    else:
        sampled = ''.join(random.choice(choices) for _ in range(token['repeat_count']))

    is_variable = token['in_umi'] and len(choices) > 1
    umi_fragment = sampled if is_variable else ''
    return sampled, umi_fragment


def _assign_primer_umis(tokens, umis):
    variable_blocks = []
    current_length = 0

    for token in tokens:
        is_variable = token['in_umi'] and len(_get_schema_choices(token['symbol'])) > 1
        if is_variable:
            current_length += token['repeat_count']
        elif current_length:
            variable_blocks.append(current_length)
            current_length = 0

    if current_length:
        variable_blocks.append(current_length)

    if not variable_blocks:
        raise ValueError('Cannot assign UMIs to a primer schema with no variable positions')

    if len(umis) != len(variable_blocks):
        raise ValueError(
            f'Expected {len(variable_blocks)} provided UMI blocks for primer schema, got {len(umis)}'
        )

    umi_iter = iter(umis)
    current_umi = None
    current_pos = 0
    current_length = 0
    pout = ''
    umi_parts = []

    for token in tokens:
        is_variable = token['in_umi'] and len(_get_schema_choices(token['symbol'])) > 1

        if is_variable and current_umi is None:
            current_umi = next(umi_iter)
            current_length = 0
            current_pos = 0
            umi_parts.append(current_umi)

        if is_variable:
            token_length = token['repeat_count']
            current_length += token_length
            if len(current_umi) < current_pos + token_length:
                raise ValueError(f'Provided UMI "{current_umi}" is too short for primer schema')

            token_seq = current_umi[current_pos:current_pos + token_length]
            current_pos += token_length

            if token['homopolymer'] and len(set(token_seq)) != 1:
                raise ValueError(
                    f'Provided UMI "{current_umi}" does not satisfy grouped repeat token ({token["symbol"]})'
                    f'{token["repeat_count"]}'
                )

            allowed_bases = set(_get_schema_choices(token['symbol']))
            if any(base not in allowed_bases for base in token_seq):
                raise ValueError(
                    f'Provided UMI "{current_umi}" is incompatible with primer schema symbol {token["symbol"]}'
                )

            pout += token_seq
        else:
            if current_umi is not None:
                if current_pos != len(current_umi):
                    raise ValueError(
                        f'Provided UMI "{current_umi}" length does not match primer schema variable block'
                    )
                current_umi = None
                current_pos = 0
                current_length = 0

            pout += ''.join(random.choice(iupac_ambiguous_to_unambiguous_exclude_n[token['symbol']])
                            for _ in range(token['repeat_count']))

    if current_umi is not None and current_pos != len(current_umi):
        raise ValueError(f'Provided UMI "{current_umi}" length does not match primer schema variable block')

    return pout, '-'.join(umi_parts)


def sample_primer(primer, umis=None):
    tokens = validate_primer_schema(primer)

    if umis is not None:
        return _assign_primer_umis(tokens, umis)

    sampled_fragments = []
    umi_fragments = []
    for token in tokens:
        sampled, umi_fragment = _sample_primer_token(token)
        sampled_fragments.append(sampled)
        if umi_fragment:
            umi_fragments.append(umi_fragment)

    return ''.join(sampled_fragments), ''.join(umi_fragments)


def sample_iupac_exclude_n(primer):
    tokens = parse_primer_schema(primer)
    sampled = []
    for token in tokens:
        choices = iupac_ambiguous_to_unambiguous_exclude_n[token['symbol']]
        if token['homopolymer']:
            sampled.append(random.choice(choices) * token['repeat_count'])
        else:
            sampled.append(''.join(random.choice(choices) for _ in range(token['repeat_count'])))
    return ''.join(sampled)


def revcomp(seq):
    comp = str.maketrans("ACGTNacgtn", "TGCANtgcan")
    return seq.translate(comp)[::-1]
