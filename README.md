# The interactomes of human RNA-binding proteins and seven human coronaviruses

This repository contains the Oxford Nanopore full-length amplicon raw data and analysis scripts supporting Figure 2H and Figure 2I of the manuscript *"The interactomes of human RNA-binding proteins and seven human coronaviruses"*.

## Data availability

- **NCBI BioProject:** PRJNA1584164 (SUB16728648) — https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1584164
- **BioSamples:** SAMN66433590–SAMN66433627 (38 samples, all successfully loaded)
- **SRA runs:** SRR42567531–SRR42567568 (38 runs, released 2026-12-25); Experiments SRX36820174–SRX36820211
- **Raw FASTQ files:** deposited in this repository under `FGS/DNA/` and `FGS/RNA/`

The complete sample-to-accession mapping (sample name, SAMN, SRX, SRR, Figure, library strategy/source and original FASTQ filename) is provided in `FGS/accession_map.tsv`.

## Repository structure

- `FGS/DNA/` — 11 Nanopore FASTQ files for Figure 2H (DNA template controls: UNR, QKI and IMP3 with ADAR / ADARmut / RBP-only, plus substrate-only and substrate + empty pCDH controls)
- `FGS/RNA/` — 27 Nanopore FASTQ files for Figure 2I (RNA/cDNA A-to-I editing for nine RBPs: UNR, QKI, YTHDF1, SFPQ, G3BP1, ELAVL1, TDP43, HNRNPC and IMP3; each with ADAR, ADARmut and RBP-only)
- `FGS/accession_map.tsv` — 38-sample mapping of sample name to BioSample (SAMN), Experiment (SRX), Run (SRR), Figure, library strategy/source and original FASTQ filename
- `scripts/` — read alignment, A-to-I editing quantification, batch processing and Figure 2H/2I plotting scripts

## Processing overview

1. HEK293 cells were co-transfected with 500 ng of pCDH plasmids encoding RBP, RBP-ADAR or RBP-ADARmut (or empty pCDH control) and pcDNA3.1 carrying the RNA substrate at a pCDH:pcDNA3.1 mass ratio of 10,000:1 (w/w), followed by puromycin and neomycin selection for 7 days.
2. DNA or reverse-transcribed cDNA was used as the template for full-length RNA substrate amplification. PCR products were checked by agarose gel electrophoresis, and 200 fmol per sample was used for library preparation with the Nanopore sequencing DNA ligation library construction kit (CW3601, CoWin) and Native Barcoding Kit 96 V14 (SQK-NBD114.96, ONT).
3. Libraries were sequenced on a PromethION 2 Solo with R10.4.1 flow cells (FLO-PRO114M) at CWBio Biotechnology Co. Ltd. (Taizhou, China); FASTQ basecalling used the sup4.3.0 model.
4. FASTQ files were aligned to the target reference (`target_ref.fa`, indexed as `target_ref.mmi`) using Minimap2 v2.17-r941 (`-ax map-ont`), then sorted and indexed with SAMtools.
5. A-to-I editing levels were calculated with the custom Perl scripts using a minimum coverage depth of 30 and a minimum base quality of 30.
6. Per-sample `*.all.levels.txt` files were used to generate the Figure 2H/2I scatter plots with the R scripts.

## Scripts

| Script | Purpose |
| --- | --- |
| `run-8-25.sh` | Batch processing of the 20260825 DNA batch (10 of the 11 Figure 2H samples) |
| `run-8-26.sh` | Batch processing of the 20260826 DNA batch (1 Figure 2H sample, G22608253172-IMP3-Jo) |
| `run-8-09.sh` | Batch processing of the 20260809 RNA/cDNA batch, adapted from `run-8-25.sh` (27 of the 60 samples correspond to Figure 2I) |
| `editing_site_call_from_RNAseq_ADAR.pl`, `parse_pileup.pl`, `Query_Editing_Level.pl`, `count_base_percentage`, `count_base_percentage_50nt`, `count_normalized_binding_events`, `ext_seqs` | A-to-I editing site calling and quantification utilities |
| `Scatter_custom_layout_equal_height-size0.8-y8.R`, `Scatter_3x5_file_order.R` | Figure 2H/2I scatter plot scripts |

**Note:** The batch shell scripts and R scripts contain absolute paths from the lab server and local working directory; adjust `SAMTOOLS`, `MINIMAP2`, `REF` and `setwd()` before re-running. The reference FASTA (`target_ref.fa`) is maintained on the lab server and is not redistributed here; build the Minimap2 index with `minimap2 -d target_ref.fa target_ref.mmi`.
