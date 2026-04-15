# Nextflow Tutorial Based on This Pipeline

This tutorial uses the current pipeline as a learning reference and walks from
basic Nextflow ideas to the more advanced patterns used in this project.

The workflow you have here is a DSL2 germline variant-calling pipeline. It:

1. Reads a sample sheet
2. Prepares the reference and known-sites files
3. Aligns reads with BWA-MEM
4. Marks duplicates
5. Performs BQSR
6. Calls variants
7. Filters SNPs and indels
8. Optionally annotates variants with Funcotator

---

## 1. What Nextflow Is

Nextflow is a workflow language and runtime for building reproducible pipelines.
Instead of writing one long shell script, you split the work into:

1. `process` blocks for individual tasks
2. `Channel`s for moving data between tasks
3. A top-level `workflow` section that connects everything together

In this repository, the pipeline is written in **DSL2**, which is the modern
Nextflow syntax.

### Why DSL2 matters

DSL2 makes pipelines more modular and easier to read. Each task can be treated
like a reusable component with explicit inputs and outputs.

In the pipeline, the DSL2 mode is enabled here:

```groovy
nextflow.enable.dsl = 2
```

---

## 2. Project Structure

Before diving into the code, it helps to understand the moving parts.

### Main files

1. [`main.nf`](./main.nf) - the workflow logic and process definitions
2. [`nextflow.config`](./nextflow.config) - runtime configuration, resources, and profiles
3. [`samplesheet.template.csv`](./samplesheet.template.csv) - example sample sheet format

### Output folders

The workflow writes results to subdirectories under `params.outdir`, such as:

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

---

## 3. Core Nextflow Concepts

### 3.1 Parameters

Parameters let you change pipeline behavior from the command line without editing
the code.

In this pipeline:

```groovy
params.samplesheet       = params.samplesheet ?: 'samplesheet.template.csv'
params.ref               = params.ref ?: null
params.dbsnp             = params.dbsnp ?: null
params.outdir            = params.outdir ?: 'results'
params.annotate          = params.annotate ?: false
params.funcotator_data   = params.funcotator_data ?: null
params.funcotator_refver = params.funcotator_refver ?: 'hg38'
params.fastqc            = params.fastqc ?: true
```

#### What this means

If the user does not provide a value, Nextflow uses the default.

Example:

```bash
nextflow run main.nf --ref /path/to/ref.fa --dbsnp /path/to/dbsnp.vcf
```

If `--annotate` is not passed, annotation stays off.

### 3.2 Processes

A `process` is a self-contained task. It has:

1. Inputs
2. A script body
3. Outputs

Example from this pipeline:

```groovy
process FASTQC {
    tag "${sample_id}"
    label 'small'
    publishDir "${params.outdir}/fastqc", mode: 'copy'
    conda 'bioconda::fastqc=0.12.1'

    input:
    tuple val(sample_id), path(fastq_1), path(fastq_2)

    output:
    path("*_fastqc.html")
    path("*_fastqc.zip")

    script:
    """
    fastqc --outdir . ${fastq_1} ${fastq_2}
    """
}
```

### 3.3 Channels

A channel is a stream of values moving through the workflow.
Think of it as a conveyor belt carrying sample records from one process to the next.

This pipeline uses channels to:

1. Read the sample sheet
2. Wrap reference files into tuples
3. Merge related inputs with `combine`
4. Feed outputs from one process into the next

### 3.4 Tuples

Tuples are ordered groups of values.

This pipeline uses tuples heavily because many steps need multiple files for one
sample.

Example:

```groovy
tuple(sample_id, fastq_1, fastq_2)
```

Another example:

```groovy
tuple val(sample_id), path(bam), path(bai)
```

The first value is usually a sample identifier, and the rest are files.

### 3.5 `val` and `path`

These are input/output qualifiers.

1. `val` means "pass the value itself"
2. `path` means "stage the file into the task work directory"

Example:

```groovy
input:
tuple val(sample_id), path(bam), path(bai)
```

This tells Nextflow that `sample_id` is a scalar value, while `bam` and `bai`
are files.

### 3.6 `publishDir`

`publishDir` copies final files from the work directory into a human-friendly
results folder.

Example:

```groovy
publishDir "${params.outdir}/aligned", mode: 'copy'
```

This keeps the work directory isolated while still giving you organized outputs.

### 3.7 `conda`

Each process can define its own software environment.

Example:

```groovy
conda 'bioconda::bwa=0.7.18 bioconda::samtools=1.20'
```

This makes the pipeline reproducible because each step gets the tools it expects.

### 3.8 `label`

Labels are used in `nextflow.config` to assign resources like CPU, memory, and
runtime.

Example:

```groovy
label 'medium'
```

And in config:

```groovy
withLabel: medium {
    cpus = 4
    memory = '3 GB'
    time = '12h'
}
```

### 3.9 `stub`

Stub mode is for testing the pipeline wiring without running the real tools.

Example:

```groovy
stub:
"""
touch ${sample_id}_fastqc.html
touch ${sample_id}_fastqc.zip
"""
```

This is useful for quick validation and CI-style testing.

### 3.10 `emit`

`emit` names process outputs so they can be referenced clearly later.

Example:

```groovy
output:
tuple val(sample_id), path("${sample_id}.raw.snps.vcf"), emit: raw_snps
tuple val(sample_id), path("${sample_id}.raw.indels.vcf"), emit: raw_indels
```

Then the workflow can use:

```groovy
HAPLOTYPE_CALLER.out.raw_snps
```

---

## 4. Reading the Workflow From Top to Bottom

The `workflow {}` block is the orchestration layer.

In this pipeline, the workflow does not contain shell commands. It connects
channels and process calls.

```groovy
workflow {
    validateInputs()
    ...
}
```

---

## 5. Input Validation

Before anything runs, the pipeline checks that required files exist.

```groovy
def validateInputs() {
    if ( !params.ref ) {
        error "Missing required parameter --ref"
    }
    if ( !params.dbsnp ) {
        error "Missing required parameter --dbsnp"
    }
    if ( !file(params.samplesheet).exists() ) {
        error "Samplesheet not found: ${params.samplesheet}"
    }
    if ( !file(params.ref).exists() ) {
        error "Reference fasta not found: ${params.ref}"
    }
    if ( !file(params.dbsnp).exists() ) {
        error "Known-sites VCF not found: ${params.dbsnp}"
    }
}
```

### Why this matters

Failing early is much better than running half the pipeline and discovering a
missing input later.

---

## 6. Building the Sample Channel

The first real workflow step is reading the sample sheet.

```groovy
samples_ch = Channel
    .fromPath(params.samplesheet)
    .splitCsv(header: true)
    .map { row ->
        def sample_id = row.sample_id?.trim()
        def fastq_1   = file(row.fastq_1)
        def fastq_2   = file(row.fastq_2)
        tuple(sample_id, fastq_1, fastq_2)
    }
```

### What happens here

1. `fromPath(params.samplesheet)` reads the CSV file path
2. `splitCsv(header: true)` parses it into rows
3. `map` transforms each row
4. `tuple(...)` packages the sample ID and FASTQ files together

### Sample sheet format

```csv
sample_id,fastq_1,fastq_2
sampleA,/path/to/sampleA_R1.fastq.gz,/path/to/sampleA_R2.fastq.gz
sampleB,/path/to/sampleB_R1.fastq.gz,/path/to/sampleB_R2.fastq.gz
```

### Important idea

Each row becomes one logical sample object that can travel through the pipeline.

---

## 7. Reference Preparation

Variant calling needs reference indexes. This pipeline prepares them on the fly.

```groovy
ref_ch = Channel
    .fromPath(params.ref)
    .map { ref_fasta -> tuple(ref_fasta.baseName, ref_fasta) }
    | PREPARE_REFERENCE
```

### Why `baseName`?

If the reference is `hg38.fa`, the base name is `hg38`. That gives a stable
identifier for generated files like `hg38.dict`.

### PREPARE_REFERENCE process

This process generates:

1. `.fai` from `samtools faidx`
2. `.dict` from GATK
3. BWA index files

```groovy
process PREPARE_REFERENCE {
    input:
    tuple val(ref_id), path(ref_fasta)

    output:
    tuple val(ref_id), path(ref_fasta), path("${ref_fasta.name}.fai"), path("${ref_id}.dict"), path("${ref_fasta.name}.amb"), path("${ref_fasta.name}.ann"), path("${ref_fasta.name}.bwt"), path("${ref_fasta.name}.pac"), path("${ref_fasta.name}.sa")
}
```

### Key lesson

This is a typical pattern in Nextflow: create a small preprocessing process that
turns raw inputs into a richer bundle of files.

---

## 8. Known-Sites Preparation

The known-sites VCF is indexed before BQSR.

```groovy
known_sites_ch = Channel
    .fromPath(params.dbsnp)
    .map { vcf -> tuple(vcf.baseName, vcf) }
    | PREPARE_KNOWN_SITES
```

And the process does:

```groovy
gatk IndexFeatureFile -I ${dbsnp_vcf}
```

### Why this step exists

Base quality score recalibration needs a known variant database so it can avoid
misinterpreting real variants as sequencing errors.

---

## 9. Aligning Reads

The alignment step combines sample FASTQs with the prepared reference files.

```groovy
align_input = samples_ch.combine(ref_ch).map { combined ->
    tuple(combined[0], combined[1], combined[2], combined[4], combined[5], combined[6], combined[7], combined[8], combined[9], combined[10], combined[11])
}
aligned_ch = ALIGN_BWA_MEM(align_input)
```

### What `combine` does

`combine` pairs values from two channels. Here it attaches each sample to the
reference bundle.

### Why the tuple indexing looks awkward

The reference process outputs many files in a single tuple. After combining the
sample tuple with the reference tuple, the workflow selects only the values the
alignment process needs.

### Alignment process summary

`ALIGN_BWA_MEM`:

1. Runs `bwa mem`
2. Adds read-group information
3. Sorts BAM with `samtools sort`
4. Indexes the BAM

```groovy
bwa mem -t ${task.cpus} -R '@RG\\tID:${sample_id}\\tPL:ILLUMINA\\tSM:${sample_id}' ${ref_fasta} ${fastq_1} ${fastq_2} \
  | samtools sort -@ ${task.cpus} -m 256M -o ${sample_id}.sorted.bam
samtools index ${sample_id}.sorted.bam
```

### Important bioinformatics detail

The read-group (`@RG`) tag is essential. Downstream GATK tools expect proper
sample metadata, and the pipeline sets it here.

---

## 10. Marking Duplicates

After alignment, the pipeline marks PCR and optical duplicates.

```groovy
dedup_ch = MARK_DUPLICATES(aligned_ch)
```

This process:

1. Runs `gatk MarkDuplicates`
2. Writes metrics
3. Produces a deduplicated BAM
4. Indexes the output BAM

### Why this matters

Duplicate reads can bias variant calling and coverage statistics.

---

## 11. Base Quality Score Recalibration

BQSR is split into two steps.

### 11.1 Learn the recalibration model

```groovy
recal_input = dedup_ref_input.combine(known_sites_ch).map { combined ->
    tuple(combined[0], combined[1], combined[2], combined[3], combined[4], combined[5], combined[7], combined[8])
}
recal_ch = BQSR_RECALIBRATE(recal_input)
```

`BQSR_RECALIBRATE` runs:

```groovy
gatk BaseRecalibrator \
  -I ${bam} \
  -R ${ref_fasta} \
  --known-sites ${known_sites_vcf} \
  -O ${sample_id}.recal.table
```

### 11.2 Apply the recalibration

```groovy
apply_input = dedup_ref_input.combine(recal_ch).map { combined ->
    tuple(combined[0], combined[1], combined[2], combined[3], combined[4], combined[5], combined[7])
}
bqsr_ch = APPLY_BQSR(apply_input)
```

`APPLY_BQSR` then updates the BAM with the recalibration table.

### Concept to remember

This is a classic two-pass workflow pattern:

1. Build a model
2. Apply the model

---

## 12. Collecting Metrics

After BQSR, the pipeline gathers alignment and insert-size metrics.

```groovy
metrics_input = bqsr_ch.combine(ref_ch).map { combined ->
    tuple(combined[0], combined[1], combined[2], combined[4])
}
COLLECT_METRICS(metrics_input)
```

This step shows an important workflow design principle:

### Branching

One channel can feed multiple downstream tasks.

Here, the BAM file is not only used for metrics. It is also used later for
variant calling.

---

## 13. Variant Calling

`HAPLOTYPE_CALLER` is the main variant discovery step.

```groovy
haplo_input = bqsr_ch.combine(ref_ch).map { combined ->
    tuple(combined[0], combined[1], combined[2], combined[4], combined[5], combined[6])
}
HAPLOTYPE_CALLER(haplo_input)
```

Inside the process:

1. `gatk HaplotypeCaller` creates the raw VCF
2. `gatk SelectVariants` extracts SNPs
3. `gatk SelectVariants` extracts INDELs

### Why split SNPs and indels?

Different filtering rules are often used for SNPs and indels, so separating them
gives more control.

### Named outputs with `emit`

This process exposes:

1. `raw_vcf`
2. `raw_snps`
3. `raw_indels`

That makes the workflow more readable later.

---

## 14. Variant Filtering

Variant filtering is a critical quality-control stage.

### SNP filtering

```groovy
FILTER_SNPS(snp_filter_input)
```

This process applies filters such as:

1. `QD < 2.0`
2. `FS > 60.0`
3. `MQ < 40.0`
4. `SOR > 4.0`
5. `MQRankSum < -12.5`
6. `ReadPosRankSum < -8.0`

It also adds genotype-level filters like:

1. `DP < 10`
2. `GQ < 10`

### INDEL filtering

```groovy
FILTER_INDELS(indel_filter_input)
```

This uses a slightly different threshold set, which is common because indels
often behave differently from SNPs.

### Practical lesson

Filtering is where biological judgment becomes encoded into the workflow.
These thresholds are not just "commands"; they are part of the scientific
definition of the pipeline.

---

## 15. Selecting PASS Variants

After filtering, the pipeline keeps only variants that pass filters and then
applies an additional genotype-quality screen.

```groovy
snp_pass = SELECT_PASS_SNPS(FILTER_SNPS.out.filtered_snps)
indel_pass = SELECT_PASS_INDELS(FILTER_INDELS.out.filtered_indels)
```

These processes:

1. Remove filtered variants with `--exclude-filtered`
2. Recompress with `bcftools view`
3. Index the gzipped VCF with `tabix`

### Why this step is useful

It produces analysis-ready VCFs that are smaller, indexed, and easier to use in
downstream tools.

---

## 16. Optional Annotation

Annotation is controlled by a boolean parameter.

```groovy
if ( params.annotate ) {
    if ( !params.funcotator_data ) {
        error "params.annotate was set, but params.funcotator_data is missing"
    }
    ...
}
```

### Why this is an advanced concept

This is conditional workflow logic. The pipeline only adds annotation steps when
the user explicitly asks for them.

### Funcotator steps

1. Annotate SNPs
2. Annotate indels
3. Convert annotated SNPs into a table

```groovy
annotated_snps = FUNCOTATOR_SNPS(snp_annotate_input)
annotated_indels = FUNCOTATOR_INDELS(indel_annotate_input)
VARIANTS_TO_TABLE(annotated_snps)
```

### Important note

The table step currently uses the annotated SNP output, which is a deliberate
design choice in this pipeline.

---

## 17. Runtime Configuration

The `nextflow.config` file controls the execution environment.

### Manifest

```groovy
manifest {
    name = 'variant-calling-pipeline'
    author = 'Codex'
    description = 'Scalable germline variant calling, filtering, and optional Funcotator annotation'
    nextflowVersion = '>=24.04.0'
}
```

### Process defaults

```groovy
process {
    errorStrategy = 'terminate'
    cache = 'lenient'
    container = 'variant-calling-tools:1.0'
}
```

#### What these mean

1. `errorStrategy = 'terminate'` stops the workflow on failure
2. `cache = 'lenient'` allows reuse of previous results when possible
3. `container` sets the default container for processes

### Resource labels

```groovy
withLabel: small {
    cpus = 2
    memory = '2 GB'
    time = '4h'
}
```

Resource settings are mapped by label, so process definitions stay clean while
resource policy lives in config.

### Profiles

```groovy
profiles {
    docker {
        docker.enabled = true
        conda.enabled = false
    }

    stub {
        docker.enabled = false
        process.container = null
    }
}
```

#### How to use them

1. `-profile docker` for real runs
2. `-profile stub -stub-run` for lightweight validation

---

## 18. How the Data Flows

Here is the end-to-end logic in one simple view.

```text
samplesheet
   -> samples_ch
   -> FASTQC (optional)
   -> ALIGN_BWA_MEM
   -> MARK_DUPLICATES
   -> BQSR_RECALIBRATE
   -> APPLY_BQSR
   -> COLLECT_METRICS
   -> HAPLOTYPE_CALLER
   -> FILTER_SNPS / FILTER_INDELS
   -> SELECT_PASS_SNPS / SELECT_PASS_INDELS
   -> optional FUNCOTATOR_SNPS / FUNCOTATOR_INDELS
   -> VARIANTS_TO_TABLE
```

### Main design pattern

This is a linear pipeline with a few branches:

1. Reference preparation happens once
2. Each sample is processed independently
3. Variant processing splits into SNP and indel branches
4. Annotation is optional

That structure is what makes Nextflow good at scaling across many samples.

---

## 19. A Minimal Nextflow Example

If you want to understand the language outside this pipeline, here is a tiny
DSL2 example.

```groovy
nextflow.enable.dsl = 2

params.input = 'input.txt'

workflow {
    ch = Channel.fromPath(params.input)
    COUNT_LINES(ch)
}

process COUNT_LINES {
    input:
    path infile

    output:
    path 'line_count.txt'

    script:
    """
    wc -l ${infile} > line_count.txt
    """
}
```

### Compare this to the real pipeline

The same ideas are present:

1. A parameter
2. A channel
3. A process
4. A workflow that connects them

Your pipeline is just a more sophisticated version of this same pattern.

---

## 20. Advanced Concepts Used Here

These are the more advanced ideas present in the pipeline:

1. **Channel transformation** with `map`
2. **Channel merging** with `combine`
3. **Fan-out** from one sample input into multiple downstream steps
4. **Named outputs** with `emit`
5. **Conditional execution** with `if ( params.annotate )`
6. **Per-process software environments** with `conda`
7. **Resource scheduling** through `label` and `nextflow.config`
8. **Stub execution** for testing
9. **Workflow validation** before execution
10. **File publishing** with `publishDir`

If you understand these ten ideas, you can read most Nextflow pipelines with
confidence.

---

## 21. Example Run Commands

### Real run

```bash
nextflow run main.nf \
  -profile docker \
  --samplesheet samplesheet.template.csv \
  --ref /path/to/hg38.fa \
  --dbsnp /path/to/dbsnp.vcf \
  --outdir results
```

### Run with annotation

```bash
nextflow run main.nf \
  -profile docker \
  --samplesheet samplesheet.template.csv \
  --ref /path/to/hg38.fa \
  --dbsnp /path/to/dbsnp.vcf \
  --annotate \
  --funcotator_data /path/to/funcotator_data \
  --outdir results
```

### Stub validation

```bash
nextflow run main.nf \
  -profile stub \
  -stub-run \
  --samplesheet stubtest/samplesheet.csv \
  --ref stubtest/test.fa \
  --dbsnp stubtest/test.dbsnp.vcf \
  --outdir stub_results
```

---

## 22. How To Read This Pipeline as a Beginner

When you open the real `main.nf`, read it in this order:

1. Parameters at the top
2. `workflow {}` orchestration
3. Input validation
4. Process definitions
5. `nextflow.config` for resources and profiles

That order helps you understand the intent first and the implementation second.

---

## 23. Glossary

### Channel
A stream of values passed between processes.

### Process
A computational task with inputs, outputs, and a script body.

### Tuple
A grouped set of values, often combining a sample ID with files.

### `publishDir`
Copies selected outputs to a final results directory.

### `emit`
Names a process output so the workflow can reference it clearly.

### `stub`
A fake implementation used for testing the workflow graph.

### `combine`
Pairs items from two channels.

### `map`
Transforms each item in a channel.

### `label`
A resource tag that maps to CPU, memory, and runtime settings.

---

## 24. Final Takeaway

This pipeline is a strong example of a real-world DSL2 workflow because it uses
the most important Nextflow ideas together:

1. Reproducible process definitions
2. Structured data flow with channels
3. Reusable resource policies
4. Optional branches for extra analysis
5. Testable stub mode

If you want to extend the pipeline later, the safest way is to add new
processes, connect them through channels, and keep the workflow orchestration in
`workflow {}` rather than putting more logic inside shell scripts.
