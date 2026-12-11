# Changelog

All notable changes to this project are documented in this file.

## [Unreleased]

- Added `data/test_strains_21.tsv`: the 21-genome reference set (strain names from Supplementary Table S2, phylogroup where stated in the manuscript, NCBI assembly accession, assembly file name, and notes).
- Added `data/README_data.md`: describes `data/ref_list_200.txt` and `data/test_strains_21.tsv`, the background metagenome (SRS014613 / SRX024028 / SRR061226) and how the simulated reads were generated with ART_Illumina v2.5.8. The simulated reads are not deposited; they can be regenerated.
- `README.md`: the sentence saying that the list of the 21 genomes is not included now points to `data/test_strains_21.tsv`, and the two new data files were added to the repository layout table.

## [1.0.0]

First public release, accompanying the manuscript "NuCount-DC: Divide-and-Conquer Nucleotide-Count Filtering for Reference-Based E. coli Strain Detection" (submitted to Bioinformatics Advances).

- Four C++ programs: `extract_reference`, `nucount_map`, `analyze_coverage`, `evaluate_assignments`.
- `data/ref_list_200.txt`: the 200 reference assembly files used in the study.
- Input paths are now optional positional command-line arguments with relative defaults; the local absolute paths and commented-out alternative inputs of the development version were removed. Algorithm logic, parameters (τ = 3) and output formats are unchanged.
- Makefile with `-Wall`; synthetic smoke test in `tests/`.
- Known issues are listed in `README.md`.
