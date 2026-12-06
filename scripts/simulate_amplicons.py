#!/usr/bin/env python3
"""
Generate synthetic paired-end FASTQ from one FASTA record per amplicon.
No external Python packages needed. Input: bedtools getfasta output.
Short amplicons yield shorter, adapter-trimmed reads; no adapter simulation.
"""

import argparse
import gzip
import math
import re
import random
from pathlib import Path


def fasta_records(path):
    """Yield (header, sequence) even when FASTA sequences span several lines."""
    name = None
    parts = []
    with open(path) as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith('>'):
                if name is not None:
                    yield name, ''.join(parts).upper()
                name, parts = line[1:].split()[0], []
            else:
                if name is None:
                    raise ValueError('FASTA sequence before first header')
                parts.append(line)
        if name is not None:
            yield name, ''.join(parts).upper()


def reverse_complement(seq):
    return seq.translate(str.maketrans('ACGTN', 'TGCAN'))[::-1]


def add_errors(seq, rates, rng):
    """Simulate independent sequencing substitutions."""

    result = []

    for base, rate in zip(seq, rates, strict=True):
        if base in 'ACGT' and rate > 0 and rng.random() < rate:
            alternatives = [
                b for b in 'ACGT' if b != base
            ]
            base = rng.choice(alternatives)
        result.append(base)

    return ''.join(result)


def add_ffpe_artifacts(seq, rate, rng):
    """Simulate fixed FFPE-associated substitutions."""

    substitutions = {'C': 'T', 'G': 'A'}

    result = []

    for base in seq:
        if base in substitutions and rng.random() < rate:
            base = substitutions[base]
        result.append(base)

    return ''.join(result)


def write_read(handle, name, mate, seq, quality):
    handle.write(f'@{name}/{mate}\n{seq}\n+\n{quality}\n')


def generate_quality_scores(
    length,
    q_start,
    q_end,
    rng,
    power=3,
    quality_sd=1.5
):
    """Generate a variable per-base Phred quality profile."""

    scores = []
    for i in range(length):
        position = i / max(1, length - 1)
        q = q_start - (q_start - q_end) * position**power
        q += rng.gauss(0, quality_sd)
        q = max(0, min(40, round(q)))
        scores.append(q)

    return scores


def encode_quality(scores):
    """Convert Phred scores to Phred+33 ASCII string."""

    return ''.join(chr(q + 33) for q in scores)


def calculate_phred(error_rate):
    """Calculate Phred score from base error probability."""

    if error_rate == 0:
        return 40

    q = round(-10 * math.log10(error_rate))

    return max(0, min(40, q))


def simulate_read(seq, q_end, args, rng):
    """Simulate sequencing errors and quality for one read."""

    if args.error_rate == 0:
        return seq, 'I' * len(seq)

    scores = generate_quality_scores(
        len(seq),
        args.q_start,
        q_end,
        rng,
        power=args.quality_power,
        quality_sd=args.quality_sd
    )

    weights = [10 ** (-q / 10) for q in scores]

    mean_weight = sum(weights) / len(weights)

    rates = [
        min(1.0, p * args.error_rate / mean_weight)
        for p in weights
    ]

    scores = [calculate_phred(p) for p in rates]

    quality = encode_quality(scores)

    sequence = add_errors(seq, rates, rng)

    return sequence, quality


def apply_variant(seq, pos, ref, alt):
    """Apply a variant using a local 0-based position."""

    if not ref or not alt or set(ref + alt) - set('ACGT'):
        raise ValueError(
            'Only explicit A/C/G/T alleles are supported'
        )

    if pos < 0 or pos + len(ref) > len(seq):
        raise ValueError('Variant outside amplicon')

    if seq[pos:pos + len(ref)] != ref:
        raise ValueError('Reference allele mismatch')

    return seq[:pos] + alt + seq[pos + len(ref):]


def parse_amplicon_header(name):
    """Extract genomic coordinates from a FASTA header."""

    match = re.fullmatch(r'(.+):(\d+)-(\d+)', name)

    if match is None:
        raise ValueError(
            f'Unsupported FASTA header: {name}'
        )

    chrom, start, end = match.groups()

    start = int(start)
    end = int(end)

    if start >= end:
        raise ValueError(
            f'Invalid amplicon interval: {name}'
        )

    return chrom, start, end


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--fasta', required=True)
    parser.add_argument('--out', required=True, help='Output prefix')
    parser.add_argument('--read-length', type=int, default=150)
    parser.add_argument('--pairs', type=int, default=200, help='Mean pairs per amplicon')
    parser.add_argument('--error-rate', type=float, default=0.001)
    parser.add_argument('--sigma', type=float, default=0.0,
                       help='Lognormal variability of pairs per amplicon; 0 = uniform')
    parser.add_argument('--seed', type=int, default=42)
    parser.add_argument('--ffpe-error-rate', type=float, default=0.0,
                    help='FFPE substitution probability per C/G base')
    parser.add_argument('--q-start', type=int, default=39)
    parser.add_argument('--q-end-r1', type=int, default=34)
    parser.add_argument('--q-end-r2', type=int, default=32)
    parser.add_argument('--quality-power', type=float, default=6)
    parser.add_argument('--quality-sd', type=float, default=0.5)

    args = parser.parse_args()

    if args.read_length < 1:
        parser.error('Read length must be positive')

    if args.pairs < 1:
        parser.error('Number of read pairs must be positive')

    if not 0 <= args.error_rate <= 1:
        parser.error('Error rate must be between 0 and 1')

    if not math.isfinite(args.sigma) or args.sigma < 0:
        parser.error('Sigma must be finite and non-negative')

    # Check input file
    if not Path(args.fasta).is_file():
        parser.error(f'Input FASTA not found: {args.fasta}')

    if not 0 <= args.ffpe_error_rate <= 1:
        parser.error('FFPE error rate must be between 0 and 1')

    if not all(0 <= q <= 40 for q in (
        args.q_start,
        args.q_end_r1,
        args.q_end_r2
    )):
        parser.error('Quality scores must be between 0 and 40')

    if not math.isfinite(args.quality_power) or args.quality_power <= 0:
        parser.error('Quality power must be finite and positive')

    if not math.isfinite(args.quality_sd) or args.quality_sd < 0:
        parser.error('Quality SD must be finite and non-negative')

    return args


def main():
    args = parse_args()

    rng = random.Random(args.seed)

    Path(args.out).parent.mkdir(parents=True, exist_ok=True)

    n_amp = n_pairs = 0
    with gzip.open(args.out + '_R1.fastq.gz', 'wt') as f1, \
         gzip.open(args.out + '_R2.fastq.gz', 'wt') as f2, \
         open(args.out + '.amplicons.tsv', 'w') as report:
        report.write('amplicon\tlength\tread_length\tpairs\n')

        for i, (name, seq) in enumerate(fasta_records(args.fasta), 1):
            if not seq or set(seq) - set('ACGTN'):
                raise ValueError(f'Empty or unsupported FASTA sequence: {name}')
            
            length = min(len(seq), args.read_length)
            n = args.pairs if args.sigma == 0 else round(
                args.pairs * rng.lognormvariate(-args.sigma**2 / 2, args.sigma)
                )
            n = max(0, n)
            
            for j in range(1, n + 1):
                molecule = add_ffpe_artifacts(
                    seq,
                    args.ffpe_error_rate,
                    rng
                )

                read_length = min(len(molecule), args.read_length)

                left = molecule[:read_length]
                right = reverse_complement(molecule[-read_length:])

                r1, r2 = (
                    (left, right)
                    if rng.random() < 0.5
                    else (right, left)
                )

                qname = f'SIM:{i}:{j}'

                r1, quality1 = simulate_read(
                    r1, args.q_end_r1, args, rng
                )

                r2, quality2 = simulate_read(
                    r2, args.q_end_r2, args, rng
                )

                write_read(f1, qname, 1, r1, quality1)
                write_read(f2, qname, 2, r2, quality2)
            
            report.write(f'{name}\t{len(seq)}\t{length}\t{n}\n')
            n_amp += 1
            n_pairs += n

    if not n_amp:
        raise ValueError('No FASTA records found')
    print(
        f'{n_amp} amplicons; '
        f'{n_pairs} read pairs; '
        f'error_rate={args.error_rate}; '
        f'ffpe_error_rate={args.ffpe_error_rate}; '
        f'seed={args.seed}'
    )


if __name__ == '__main__':
    main()
