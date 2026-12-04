# Smoke dataset: ATAC-seq of MCF-7 cells after estradiol

For testing that a pipeline runs, on a laptop, in GitHub Actions and on AWS. Its results are not results.

- **Windows:** 6 regions of 2 Mb, one on each of 6 chromosomes, listed in `windows.txt` as `chromosome:start-end`.
- **Reads:** for all 6 samples, every read pair that fell inside the windows in an analysis of the full data, turned
  back into FASTQ: 36,128 to 41,700 pairs a sample, 15.9 MB in `fastq/`. Only proper pairs with a mapping quality
  of 30 or more, duplicates removed, were kept, so a pipeline's own filters will remove few of them. None of the
  windows is on the mitochondrial genome, so the smoke data hold no mitochondrial reads.
- **Samplesheet:** `samplesheet.csv`, the same columns as the full one, pointing at `fastq/`.
- **Reference:** `ref/region.fa.gz`, the 6 windows' sequences, each named after its chromosome and numbered from 1;
  `ref/region.gtf.gz`, the full annotation's features that lie inside the windows, their coordinates shifted to
  match (45,823 lines); `ref/motifs.meme`, the same JASPAR file as `../ref/`. Build your smoke reference from them
  as you build the full one from `../ref/`.

**Tailored to the answer.** The windows were chosen from the results of an analysis of the full data: one centred
on the opened region nearest each of GREB1, TFF1 and PGR, genes that estradiol induces, and on 3 other chromosomes
the window holding the most regions that opened. So the smoke data hold opened regions by construction. A smoke run
tests that the pipeline runs. Its regions, its differential calls and its motifs cover these windows only, and they
are not a check on the analysis.

**Credits.** The windows' sequences are GRCh38, as distributed by NCBI; the annotation is GENCODE release 50
(https://www.gencodegenes.org). The motifs are JASPAR 2026 (https://jaspar.elixir.no), licensed under CC BY 4.0
(https://creativecommons.org/licenses/by/4.0/).
