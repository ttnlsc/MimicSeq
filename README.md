# MimicSeq

<p align="center">
  <img src="assets/mimicseq_mascot.png" alt="MimicSeq leaf-tailed gecko mascot" width="280">
</p>

**Synthetic targeted NGS data for education, research, and bioinformatics pipeline testing.**

MimicSeq is a developing toolkit for generating synthetic paired-end sequencing data without using real patient samples.

## Development status

MimicSeq is currently under active development.

| Component                                | Status                 |
| ---------------------------------------- | ---------------------- |
| Amplicon FASTQ simulation                | Implemented and tested |
| Coverage variability                     | Implemented and tested |
| Base quality profiles                    | Implemented and tested |
| Sequencing errors                        | Implemented and tested |
| Simplified FFPE artifacts                | Implemented and tested |
| BAMSurgeon-based variant spike-in        | Experimentally tested  |
| Direct molecule-level variant simulation | In development         |
| Hybrid-capture workflow                  | Under construction     |

## Features

- Paired-end FASTQ generation from amplicon sequences.

- Fixed amplicon boundaries.

- Configurable read length and sequencing depth.

- Lognormal coverage variability.

- Position-dependent base quality profiles.

- Independent sequencing substitution errors.

- Simplified FFPE-associated C>T and G>A substitutions.

- Reproducible simulation using a random seed.

- Per-amplicon simulation reports.

## Installation

```
mamba env create -f environment.yml
mamba activate mimicseq
```

## Quick start

Extract amplicon sequences from a reference genome:

```
bedtools getfasta \
    -fi reference.fa \
    -bed amplicons.bed \
    -fo amplicons.fa
```

Generate synthetic amplicon reads:

```
python scripts/simulate_amplicons.py \
    --fasta amplicons.fa \
    --out work/sample \
    --read-length 150 \
    --pairs 200 \
    --sigma 0.3 \
    --error-rate 0.001 \
    --ffpe-error-rate 0.001 \
    --seed 42
```

### Output files

- `sample_R1.fastq.gz`

- `sample_R2.fastq.gz`

- `sample.amplicons.tsv`

## Documentation

- [Amplicon NGS simulation protocol](docs/educational_amplicon_NGS_protocol.md)

- [Hybrid-capture NGS simulation protocol — under construction](docs/educational_hybrid_NGS_protocol.md)

## Testing

```
PYTHONPATH=scripts python -m pytest tests/ -v
```

Current test coverage includes small variant application, reference allele validation, amplicon coordinate parsing, and invalid input handling.

Functional experiments have also evaluated sequencing error rates, FFPE substitution spectra, paired-read consistency, and BAMSurgeon spike-in behavior.

## Limitations

MimicSeq uses simplified sequencing and molecular models. It does not currently reproduce the full complexity of PCR amplification, FFPE damage, sequencing chemistry, or tumor biology.

Direct generation of FASTQ containing specified biological variants is under development.

MimicSeq is intended for educational and research purposes and is not a clinically validated simulation tool.

## License

MIT License.
