# Variant Calling Nextflow Pipeline

This pipeline turns the two bash scripts into a DSL2 Nextflow workflow for
multiple paired-end samples.

## What it does

For each sample, the pipeline runs:

1. FastQC
2. Reference-aware BWA-MEM alignment
3. Duplicate marking
4. BQSR
5. Alignment and insert-size metrics
6. HaplotypeCaller
7. SNP and INDEL filtering
8. PASS-only selection
9. Optional Funcotator annotation
10. VariantsToTable for annotated SNPs

## Input

Create a CSV file with one row per sample:

```csv
sample_id,fastq_1,fastq_2
sampleA,/data/sampleA_R1.fastq.gz,/data/sampleA_R2.fastq.gz
sampleB,/data/sampleB_R1.fastq.gz,/data/sampleB_R2.fastq.gz
```

## Required references

Provide:

1. A reference FASTA via `--ref`
2. A known-sites VCF via `--dbsnp`

The pipeline prepares the reference indexes and known-sites index in-workflow.

## Optional annotation

To enable Funcotator, set:

1. `--annotate`
2. `--funcotator_data /path/to/funcotator_data`
3. `--funcotator_refver hg38`

## Docker

Build the shared tools image once:

```bash
docker build -t variant-calling-tools:1.0 .
```

The workflow is configured to use that Docker image for every process.

## Quick validation

If you only want to check the channel wiring and file generation without doing
real bioinformatics work, use the stub profile:

```bash
nextflow run main.nf \
  -profile stub \
  -stub-run \
  --samplesheet stubtest/samplesheet.csv \
  --ref stubtest/test.fa \
  --dbsnp stubtest/test.dbsnp.vcf \
  --outdir stub_results
```

That is the validation run I used here.

## Run

```bash
nextflow run main.nf \
  -profile docker \
  --samplesheet samplesheet.template.csv \
  --ref /path/to/hg38.fa \
  --dbsnp /path/to/Homo_sapiens_assembly38.dbsnp138.vcf \
  --outdir results
```

With annotation:

```bash
nextflow run main.nf \
  -profile docker \
  --samplesheet samplesheet.template.csv \
  --ref /path/to/hg38.fa \
  --dbsnp /path/to/Homo_sapiens_assembly38.dbsnp138.vcf \
  --annotate \
  --funcotator_data /path/to/funcotator_data \
  --outdir results
```

## Outputs

Results are organized under `results/`:

1. `fastqc/`
2. `reference/`
3. `known_sites/`
4. `aligned/`
5. `dedup/`
6. `bqsr/`
7. `metrics/`
8. `vcf/`
9. `filtered/`
10. `analysis_ready/`
11. `annotated/`
12. `tables/`

## Notes

This pipeline is designed to scale across many samples because each sample is
processed independently from the sample sheet. To run on a cluster, set the
executor in `nextflow.config` or pass a different profile.

## Test data helper

To download the FTP FASTQs you provided and create a matching CSV:

```powershell
.\scripts\download_test_data.ps1
```

This creates `testdata/samplesheet.csv`.

The FTP files are large, so a full download may take a long time and requires
substantial disk space. The helper uses resumable `curl` downloads, so rerunning
it will continue from partial files if a transfer is interrupted.

For the GitHub version of this repo, the large `testdata/fastq/` and
`testdata/ref/` files are intentionally left out to keep the repository under
GitHub size limits. Use the helper above to regenerate them locally when you
want to run the full test dataset.
