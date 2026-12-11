# NuCount-DC

NuCount-DC is a reference-based method for detecting *Escherichia coli* strains in metagenomic reads. For each read it compares nucleotide counts with those of every equal-length reference window, applies a two-level divide-and-conquer (D&C) count filter, and verifies the remaining windows position by position on both strands. Reads that are assigned to only one reference ("Weight-1" reads) are used as database-conditional support for strain presence.

This repository contains the four C++ programs used in the manuscript

> Irankhah L., Savadi A., Naghibzadeh M., Khorsand B. **NuCount-DC: Divide-and-Conquer Nucleotide-Count Filtering for Reference-Based E. coli Strain Detection.** Manuscript submitted to *Bioinformatics Advances*.

and the list of the 200 reference assemblies used in the study (`data/ref_list_200.txt`).

## Authors

1. Leili Irankhah, Computer Engineering Department, Ferdowsi University of Mashhad, Mashhad, Iran. ORCID: [0009-0004-2393-5404](https://orcid.org/0009-0004-2393-5404)
2. Abdorreza Savadi (corresponding author), Computer Engineering Department, Ferdowsi University of Mashhad, Mashhad, Iran. ORCID: [0000-0001-9767-1959](https://orcid.org/0000-0001-9767-1959). E-mail: savadi@ferdowsi.um.ac.ir
3. Mahmoud Naghibzadeh, Computer Engineering Department, Ferdowsi University of Mashhad, Mashhad, Iran. ORCID: [0000-0002-0480-8571](https://orcid.org/0000-0002-0480-8571)
4. Babak Khorsand, Computer Engineering Department, Ferdowsi University of Mashhad, Mashhad, Iran. ORCID: [0000-0002-1585-3909](https://orcid.org/0000-0002-1585-3909)

## Repository layout

| Path | Content |
| --- | --- |
| `src/extract_reference.cpp` | Writes the name and length of each reference FASTA file (`*.fna`) to a CSV file |
| `src/nucount_map.cpp` | Mapper: count filter, two-level D&C filter and position-wise verification of every read against every reference window, forward and reverse complement |
| `src/analyze_coverage.cpp` | Read weighting, coverage, breadth and (weighted) relative abundance per reference |
| `src/evaluate_assignments.cpp` | Assignment-accuracy metrics (Weight-1 counts, total weight, precision, recall, F1) for simulated reads |
| `data/ref_list_200.txt` | File names of the 200 reference assemblies, in the order used in the analysis |
| `data/test_strains_21.tsv` | The 21-genome reference set: strain names, NCBI assembly accessions and notes |
| `data/README_data.md` | Description of the data files, the background metagenome and the simulated reads |
| `tests/` | Synthetic data generator and an end-to-end smoke test |
| `Makefile` | Build rules |

## Requirements

- A C++17 compiler (tested with g++ 14.2.0 on Debian 13) and GNU Make.
- POSIX threads (`-pthread`) for `nucount_map`.
- At least 7 hardware threads for `nucount_map` (see Known issues).
- Optional: Python 3 for the smoke test, and `pandas` plus `openpyxl` to run the Excel helper written by `evaluate_assignments`.

## Build

```bash
make            # builds nucount_map, extract_reference, analyze_coverage, evaluate_assignments
make test       # builds and runs the synthetic smoke test
make clean      # removes the binaries
```

Equivalent compiler commands:

```bash
g++ -O2 -Wall -std=c++17 -pthread -o nucount_map src/nucount_map.cpp
g++ -O2 -Wall -std=c++17 -o extract_reference src/extract_reference.cpp
g++ -O2 -Wall -std=c++17 -o analyze_coverage src/analyze_coverage.cpp
g++ -O2 -Wall -std=c++17 -o evaluate_assignments src/evaluate_assignments.cpp
```

All four programs compile without warnings with `-O2 -Wall -Wextra`.

## Usage

All arguments are optional and positional. If an argument is omitted, the default shown is used. Outputs are written to the current working directory.

### 1. `extract_reference`

```bash
./extract_reference [references_dir=references] [output_csv=all_reference_genome_lengths.csv]
```

Reads every regular file ending in `.fna` in `references_dir` (sorted by path) and writes a CSV with the header `Genome,GenomeLength`. The genome length is the number of A, C, G, T and N characters in the file.

### 2. `nucount_map`

```bash
./nucount_map [sample_fastq=sample.fastq] [references_dir=references]
```

Compares each read with every equal-length window of every `*.fna` reference, on the forward and reverse-complement strands. Parameters set in the source:

- Similarity threshold `MaxDist` = τ = 3 (`int MaxDist = 3;`).
- Count filter and D&C filter: a window is kept when the nucleotide-count distance of the whole window, of the left half and of the first quarter are each `< τ`, and the sum of the four quarter distances is `< τ`.
- Position-wise verification: a window is accepted when the number of identical positions `ExactMatchCount > ReadLen - MaxDist`, i.e. the Hamming distance H < τ (at most 2 mismatches for τ = 3). A position counts as a match only if the read base and the reference base are the same character, so an `N` aligned with A, C, G or T is a mismatch. (An `N` aligned with an `N` compares equal.)
- Threads per strand: `std::thread::hardware_concurrency() - 6`.

Output: `allReferences_withRC_exactmatchMaxDist3_<sample_basename>.csv` with the header `GenomeFile,ReadName,ReadLength,ReferenceIndex,ExactMatchCount,Strand` (`Strand` is `FWD` or `RC`). A run log is appended to `command_output_information_new.txt`.

### 3. `analyze_coverage`

```bash
./analyze_coverage [mapping_csv] [genome_lengths_csv=all_reference_genome_lengths.csv]
```

`mapping_csv` is the output of `nucount_map` (default: the file name of the UTI89 5× run used in the study). The weight of a record for a read that is assigned to `n` distinct references is `1 / 2^(n-1)`. Outputs:

- `<base>_weighted.csv`: mapping records plus a `Weight` column.
- `<base>_coverage_results_pow.csv`: header `Genome,Length,ReadCoverage,WeightedReadCoverage,Breadth%,RelativeAbundance%,WeightedRelativeAbundance%,ReadRelativeAbundance%,WeightedReadRelativeAbundance%,FWD_Count,RC_Count`.

### 4. `evaluate_assignments`

```bash
./evaluate_assignments [weighted_csv]
```

`weighted_csv` is the `_weighted.csv` file from `analyze_coverage`. Genome lengths are read from `all_reference_genome_lengths.csv` in the working directory. The generating genome of each simulated read is taken from its read identifier. Outputs `<base>_unifiedSheet_AllMetrics_Unified.csv` and a helper script `<base>_unifiedSheet_create_excel.py` that writes the same table to Excel. Precision, recall and F1 are written as percentages (0–100).

### Minimal pipeline

```bash
./extract_reference references all_reference_genome_lengths.csv
./nucount_map sample.fastq references
./analyze_coverage allReferences_withRC_exactmatchMaxDist3_sample.csv all_reference_genome_lengths.csv
./evaluate_assignments allReferences_withRC_exactmatchMaxDist3_sample_weighted.csv
```

`tests/smoke_test.sh` runs exactly these steps on three random 20 kb references and 300 error-free 200-bp reads. It only checks that the programs run; it is not a benchmark.

## Data preparation (as used in the manuscript)

The programs do not download data. The evaluation data were prepared as follows.

**Reference genomes.** Complete *Escherichia* genomes were downloaded from NCBI with ncbi-genome-download (Blin, 2023):

```bash
ncbi-genome-download bacteria -l complete -g Escherichia -H -F all -o ref_genomes
```

Two reference sets were used: 21 genomes and 200 assembly files. The 200 file names are listed in `data/ref_list_200.txt`. All 200 assemblies are *E. coli*. The 21-genome set covers phylogroups A (5), B1 (6), B2 (6), D (2) and E (2), assigned with ClermonTyping and confirmed with EzClermont; the four strains used to simulate samples (UTI89, SEC470, Sakai, 24377A) belong to phylogroups B2, A, E and B1. The 21 genomes are listed in `data/test_strains_21.tsv` (see `data/README_data.md`).

Note on `data/ref_list_200.txt`: the list is kept exactly as used. It contains `GCA_000148605.1_ASM14860v1_genomic.fna` and `GCF_000148605.1_ASM14860v1_genomic.fna` (GenBank and RefSeq copies of the same assembly), and two versions of the Sakai assembly (`GCF_000008865.1` and `GCF_000008865.2`), so it has fewer than 200 distinct genomes.

**Simulated reads.** ART_Illumina v2.5.8 (Huang et al., 2012), single-end 200-bp reads, default parameters apart from the MiSeq v1 profile, the read length and the fold coverage:

```bash
art_illumina -ss MSv1 -i <genome>.fna -l 200 -f <fold_coverage> -o <output_prefix>
# example (Sakai in the unequal-coverage mixture):
art_illumina -ss MSv1 -i GCF_000008865.2_ASM886v2_genomic.fna -l 200 -f 0.245 -o GCF_000008865.2_ASM886v2_genomic_l200_cov0.245
```

Samples described in the manuscript: a UTI89 coverage series (0.25×, 0.5×, 1×, 5×); single-strain samples of UTI89, SEC470, Sakai and 24377A at 5×; all pairwise mixtures of these strains at 5× each; an equal-depth four-strain mixture (5× each); and an unequal-depth four-strain mixture (4×, 0.75×, 0.245×, 0.005×). The UTI89 5× sample used with the 200-genome database contains 120,451 reads.

**Background metagenome.** Human Microbiome Project stool sample [SRS014613](https://www.ncbi.nlm.nih.gov/sra/?term=SRS014613) (SRA experiment SRX024028, run [SRR061226](https://trace.ncbi.nlm.nih.gov/Traces?run=SRR061226)), a sample without detectable *E. coli*. For the robustness test, 1% simulated UTI89 reads were combined with 99% reads from this sample.

## Reproduction outline

1. Download the references and place the 21-genome or the 200-genome set (`data/ref_list_200.txt`) as `*.fna` files in one directory.
2. Simulate reads with ART as above (and, for the robustness test, combine them with SRR061226 reads).
3. Run `extract_reference`, `nucount_map`, `analyze_coverage` and `evaluate_assignments` as in the minimal pipeline.
4. Compare `_coverage_results_pow.csv` and `_AllMetrics_Unified.csv` with the tables and figures of the manuscript.

## Known issues

These points were found during pre-release review. The algorithmic code was deliberately left unchanged so that it remains the code used for the reported results.

1. **First record skipped.** `analyze_coverage` skips two lines at the start of the mapping file, but `nucount_map` writes only one header line, so the first verified record is dropped (in the smoke test 299 of 300 records are weighted).
2. **Thread count.** `nucount_map` uses `hardware_concurrency() - 6` threads per strand, so it fails on machines with 6 or fewer hardware threads.
3. **Window loop.** `for (i = 0; i < RefLen - ReadLen; i++)` skips the last window of each reference.
4. **D&C rule.** The implemented filter (whole window, left half, first quarter, and sum of quarters, each `< τ`) is a fixed two-level rule; it is not identical to the recursive pseudocode given in the manuscript.
5. **Origin parsing.** In `evaluate_assignments` the active parser recognises only the UTI89 assembly (`GCF_000013265.1_ASM1326v1`) in read identifiers; other reads are labelled `unknown`. Evaluating other strains requires extending this parser.
6. **Recall.** False negatives are counted only over reads that appear in the mapping output; reads never assigned to any reference are not counted.
7. **Fixed settings.** τ and the thread rule are set in the source and require recompilation to change.

## Citation

If you use NuCount-DC, please cite the manuscript (submitted to *Bioinformatics Advances*) and this software. Citation metadata are in `CITATION.cff`.

Software DOI: to be added after the GitHub release is archived on Zenodo.

## Licence

MIT Licence. See `LICENSE`.

## References

- Blin, K. (2023) ncbi-genome-download (version 0.3.3). Zenodo. https://doi.org/10.5281/zenodo.8192432
- Huang, W. et al. (2012) ART: a next-generation sequencing read simulator. *Bioinformatics*, 28, 593–594. https://doi.org/10.1093/bioinformatics/btr708
- Human Microbiome Project Consortium (2012) Structure, function and diversity of the healthy human microbiome. *Nature*, 486, 207–214.
