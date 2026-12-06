import pysam


def reverse_complement(seq):
    return seq.translate(
        str.maketrans('ACGTN', 'TGCAN')
    )[::-1]


def check_overlap(r1_path, r2_path, amplicon_length):

    total_pairs = 0
    total_bases = 0
    total_mismatches = 0
    discordant_pairs = 0

    with pysam.FastxFile(r1_path) as f1, \
         pysam.FastxFile(r2_path) as f2:

        for r1, r2 in zip(f1, f2, strict=True):

            seq1 = r1.sequence
            seq2 = reverse_complement(r2.sequence)

            overlap = len(seq1) + len(seq2) - amplicon_length

            if overlap <= 0:
                continue

            overlap1 = seq1[-overlap:]
            overlap2 = seq2[:overlap]

            mismatches = sum(
                b1 != b2
                for b1, b2 in zip(
                    overlap1, overlap2, strict=True
                )
            )

            total_pairs += 1
            total_bases += overlap
            total_mismatches += mismatches

            if mismatches > 0:
                discordant_pairs += 1

    return (
        total_pairs,
        total_bases,
        total_mismatches,
        discordant_pairs
    )


def main():

    modes = ['clean', 'errors', 'ffpe', 'combined']

    print(
        'Sample\tPairs\tBases\tMismatches\t'
        'Discordant_pairs\tMismatch_rate'
    )

    for mode in modes:

        pairs, bases, mismatches, discordant = check_overlap(
            f'amplicon_{mode}_R1.fastq.gz',
            f'amplicon_{mode}_R2.fastq.gz',
            amplicon_length=221
        )

        rate = mismatches / bases if bases else 0

        print(
            f'{mode}\t{pairs}\t{bases}\t'
            f'{mismatches}\t{discordant}\t{rate:.6f}'
        )


if __name__ == '__main__':
    main()