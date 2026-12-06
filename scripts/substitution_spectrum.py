import pysam
from collections import Counter


def count_substitutions(bam_path):

    counts = Counter()

    with pysam.AlignmentFile(bam_path, 'rb') as bam:

        for read in bam:

            if (
                read.is_unmapped
                or read.is_secondary
                or read.is_supplementary
            ):
                continue

            for query_pos, ref_pos, ref_base in read.get_aligned_pairs(
                matches_only=True,
                with_seq=True
            ):

                read_base = read.query_sequence[query_pos]
                ref_base = ref_base.upper()

                if ref_base not in 'ACGT' or read_base not in 'ACGT':
                    continue

                if read_base != ref_base:

                    substitution = f'{ref_base}>{read_base}'

                    counts[substitution] += 1

    return counts


if __name__ == '__main__':

    modes = ['clean', 'errors', 'ffpe', 'combined']

    substitutions = [
        f'{ref}>{alt}'
        for ref in 'ACGT'
        for alt in 'ACGT'
        if ref != alt
    ]

    results = {}

    for mode in modes:
        results[mode] = count_substitutions(
            f'bam/{mode}.bam'
        )

    print('Substitution\t' + '\t'.join(modes))

    for sub in substitutions:

        values = [
            str(results[mode][sub])
            for mode in modes
        ]

        print(sub + '\t' + '\t'.join(values))

    totals = [
        str(sum(results[mode].values()))
        for mode in modes
    ]

    print('Total\t' + '\t'.join(totals))