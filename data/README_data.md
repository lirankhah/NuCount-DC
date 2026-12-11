# Data files

This folder lists the reference genomes used in the manuscript "NuCount-DC: Divide-and-Conquer Nucleotide-Count Filtering for Reference-Based E. coli Strain Detection". The genome sequences themselves are not redistributed; they can be downloaded from NCBI by accession. The programs do not read the files in this folder directly.

## `ref_list_200.txt`

File names of the 200 reference assembly files used in the study, in the order used in the analysis (one file name per line, `<accession>_<assembly name>_genomic.fna`). All 200 assemblies are *E. coli*. The list is kept exactly as used. It contains `GCA_000148605.1_ASM14860v1_genomic.fna` and `GCF_000148605.1_ASM14860v1_genomic.fna` (GenBank and RefSeq copies of the same assembly), and two versions of the Sakai assembly (`GCF_000008865.1` and `GCF_000008865.2`), so it has fewer than 200 distinct genomes.

## `test_strains_21.tsv`

The 21-genome reference set. Strain names are those of Supplementary Table S2, in the same order. The set covers phylogroups A (5), B1 (6), B2 (6), D (2) and E (2).

| Column | Content |
| --- | --- |
| `strain_name` | Strain name as given in Supplementary Table S2 |
| `phylogroup` | Phylogroup, filled only where the manuscript states it: UTI89 B2, SEC470 A, Sakai E, 24377A B1. Empty for the other 17 strains, because per-strain phylogroups are not recorded in the available files |
| `ncbi_assembly_accession` | NCBI assembly accession of the strain |
| `assembly_file_name` | Corresponding file name in `ref_list_200.txt` |
| `ncbi_strain_name` | Strain name of that assembly in NCBI metadata |
| `strain_length_table_S2` | `Strain_Length` value in the same row of Supplementary Table S2 |
| `genome_length_in_code_table` | Length recorded for the accession in the 21-genome length table (commented out) in `src/evaluate_assignments.cpp` |
| `accession_source` | How the accession was assigned |
| `flag` | Notes and caveats, or `none` |

How the accessions were assigned: Supplementary Table S2 gives strain names but no accessions. Each strain name was matched to NCBI assembly metadata (NCBI Datasets), restricted to the 21 accessions of the 21-genome length table in `src/evaluate_assignments.cpp`, all of which are also in `ref_list_200.txt`. Where the Table S2 `Strain_Length` equals the length recorded for that accession, this is noted as confirmation. For 15 strains the Table S2 `Strain_Length` differs from the length of the assembly of the named strain and equals the length of another of the 21 assemblies, so the `Strain_Length` column of Table S2 appears to be shifted relative to the `Strain` column. These rows are flagged; the accession follows the strain name, not the length. Please check these rows against the original analysis files before reuse.

Other notes: the strain written "24377A" in the manuscript and Table S2 is NCBI strain E24377A (GCF_000017745.1). Strains 149 and UM146 are listed with their GenBank accessions (GCA_005221565.1, GCA_000148605.1) in the 21-genome length table. The RefSeq records GCF_001566655.1 (MVAST0167) and GCF_000988355.1 (SQ37) are currently suppressed by RefSeq; the GenBank copies GCA_001566655.1 and GCA_000988355.1 are current.

## Simulated reads

Simulated reads are not deposited in this repository. They can be regenerated with ART_Illumina v2.5.8 from the reference genomes. Single-end 200-bp reads were generated with default parameters apart from the built-in MiSeq v1 error profile (`-ss MSv1`), the read length (`-l 200`) and the fold coverage of each genome (`-f`; for example `-f 0.245` for Sakai in the unequal-coverage mixture):

```bash
art_illumina -ss MSv1 -i <genome>.fna -l 200 -f <fold_coverage> -o <output_prefix>
```

The simulated samples are described in Section 2.9 of the manuscript and in the "Data preparation" section of the main README. The generating genome of each simulated read is identified from its read identifier. ART uses a random seed, so regenerated reads are statistically equivalent but not necessarily identical to the reads used in the study.

## Background metagenome

Human Microbiome Project stool sample SRS014613 (SRA experiment SRX024028, run SRR061226; Illumina Genome Analyzer II, paired-end), a sample without detectable *E. coli*. For the robustness test, 1% simulated UTI89 reads were combined with 99% reads from this sample. The reads are available from the NCBI Sequence Read Archive: <https://www.ncbi.nlm.nih.gov/sra/?term=SRS014613>, run <https://trace.ncbi.nlm.nih.gov/Traces?run=SRR061226>.
