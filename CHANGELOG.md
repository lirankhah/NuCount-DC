# Changelog

All notable changes to this project are documented in this file.

## [1.0.0]

First public release, accompanying the manuscript "NuCount-DC: Divide-and-Conquer Nucleotide-Count Filtering for Reference-Based E. coli Strain Detection" (submitted to Bioinformatics Advances).

- Four C++ programs: `extract_reference`, `nucount_map`, `analyze_coverage`, `evaluate_assignments`.
- `data/ref_list_200.txt`: the 200 reference assembly files used in the study.
- Input paths are now optional positional command-line arguments with relative defaults; the local absolute paths and commented-out alternative inputs of the development version were removed. Algorithm logic, parameters (τ = 3) and output formats are unchanged.
- Makefile with `-Wall`; synthetic smoke test in `tests/`.
- Known issues are listed in `README.md`.
