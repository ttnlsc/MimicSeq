import pytest

from simulate_amplicons import (
    apply_variant,
    parse_amplicon_header
)


@pytest.mark.parametrize(
    'ref, alt, expected',
    [
        ('G', 'A', 'ATACATGC'),
        ('G', 'GTT', 'ATGTTCATGC'),
        ('GC', 'G', 'ATGATGC'),
        ('GC', 'TA', 'ATTAATGC'),
        ('GC', 'T', 'ATTATGC'),
    ]
)
def test_apply_variant(ref, alt, expected):
    seq = 'ATGCATGC'

    result = apply_variant(seq, 2, ref, alt)

    assert result == expected


@pytest.mark.parametrize(
    'pos, ref, alt',
    [
        (-1, 'G', 'A'),
        (7, 'GC', 'G'),
        (2, 'A', 'T'),
        (2, 'G', '<DEL>'),
        (2, 'G', ''),
    ]
)
def test_apply_variant_invalid(pos, ref, alt):

    with pytest.raises(ValueError):
        apply_variant('ATGCATGC', pos, ref, alt)


@pytest.mark.parametrize(
    'header, pos, expected',
    [
        ('chrTest:1389-1610', 1500, 110),
        ('chrTest:2389-2610', 2500, 110),
        ('chrTest:3389-3610', 3500, 110),
        ('chrTest:3989-4210', 4097, 107),
    ]
)
def test_amplicon_coordinates(header, pos, expected):

    chrom, start, end = parse_amplicon_header(header)

    assert chrom == 'chrTest'
    assert end - start == 221
    assert pos - 1 - start == expected


@pytest.mark.parametrize(
    'header',
    [
        'amplicon_1',
        'chrTest:10-10',
        'chrTest:20-10',
    ]
)
def test_invalid_amplicon_header(header):

    with pytest.raises(ValueError):
        parse_amplicon_header(header)
