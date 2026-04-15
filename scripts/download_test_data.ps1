param(
    [string]$OutputDir = "testdata"
)

$ErrorActionPreference = "Stop"

New-Item -ItemType Directory -Force -Path $OutputDir | Out-Null

$r1 = "ftp://ftp-trace.ncbi.nih.gov/1000genomes/ftp/phase3/data/HG00096/sequence_read/SRR062634_1.filt.fastq.gz"
$r2 = "ftp://ftp-trace.ncbi.nih.gov/1000genomes/ftp/phase3/data/HG00096/sequence_read/SRR062634_2.filt.fastq.gz"

curl.exe -L -C - $r1 -o (Join-Path $OutputDir "SRR062634_1.filt.fastq.gz")
curl.exe -L -C - $r2 -o (Join-Path $OutputDir "SRR062634_2.filt.fastq.gz")

@"
sample_id,fastq_1,fastq_2
SRR062634,$(Resolve-Path (Join-Path $OutputDir 'SRR062634_1.filt.fastq.gz')),$(Resolve-Path (Join-Path $OutputDir 'SRR062634_2.filt.fastq.gz'))
"@ | Set-Content -Encoding ASCII (Join-Path $OutputDir "samplesheet.csv")
