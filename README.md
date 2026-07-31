# qiaseq-srna-dedup

`qiaseq-srna-dedup` is a small command-line pipeline for extracting QIAseq small RNA UMIs and deduplicating reads by exact retained insert sequence.

The pipeline is designed for single-end QIAseq small RNA FASTQ files where the UMI occurs after the QIAseq adapter sequence. It extracts the UMI, filters retained inserts by length, converts reads to synthetic BAM coordinates, runs UMICollapse for UMI-aware deduplication, and writes a deduplicated FASTQ file.

## Why This Pipeline Creates a Synthetic BAM

UMICollapse is designed to deduplicate molecules using UMI information together with mapping coordinates from a BAM file. In many UMI workflows, reads are first aligned to a reference genome, and molecules are grouped by genomic position plus UMI.

For this small RNA use case, the goal is different. The pipeline deduplicates by exact retained small RNA insert sequence, independent of genome alignment. This can be useful when:

- the organism or reference genome may be incomplete,
- the sample may contain reads from multiple species or contaminants,
- exact sequence abundance is the desired output,
- deduplication should happen before adding assumptions from alignment.

To use UMICollapse for this insert-sequence-based task, the pipeline creates a synthetic BAM. Each unique insert sequence is assigned an artificial reference position. Reads with the same insert sequence are placed at the same synthetic coordinate, and reads with different insert sequences are placed far apart.

The synthetic coordinates are not biological genomic coordinates. They are only a technical representation that lets UMICollapse group reads by exact insert sequence plus UMI.

In short:

```text
same insert sequence + related UMI  -> eligible for collapse
different insert sequence           -> kept separate
```

The `--spacing` parameter controls the distance between synthetic coordinates. It must be larger than the maximum retained insert length so that different synthetic insert loci cannot overlap.

The final deduplicated FASTQ is converted back from the UMICollapse result. The BAM files are intermediate technical files, not alignment results.

## Installation

Clone the repository:

```bash
git clone https://github.com/YOUR_USER/qiaseq-srna-dedup.git
cd qiaseq-srna-dedup
```

Install the Python package:

```bash
pip install .
```

## Dependencies

Required command-line tools:

- Python 3
- `umi_tools`
- `cutadapt`
- `samtools`
- Java
- `UMICollapse`

Example conda/mamba environment:

```bash
mamba create -n qiaseq-srna-dedup -c conda-forge -c bioconda \
  python umi_tools cutadapt samtools openjdk
mamba activate qiaseq-srna-dedup
pip install .
```

Download UMICollapse separately and provide the path to `umicollapse.jar`.
Install UMICollapse using Skipper's method (very similar to UMICollapse github)
```bash
#!/bin/bash
#  Install UMICollapse v1.0.0
curl -L -O https://github.com/Daniel-Liu-c0deb0t/UMICollapse/archive/refs/tags/v1.0.0.tar.gz
tar -xzf v1.0.0.tar.gz
rm *gz
cd UMICollapse-1.0.0
mkdir lib
cd lib
curl -L -O https://repo1.maven.org/maven2/com/github/samtools/htsjdk/2.19.0/htsjdk-2.19.0.jar
curl -L -O https://repo1.maven.org/maven2/org/xerial/snappy/snappy-java/1.1.7.3/snappy-java-1.1.7.3.jar
```


## Usage

```bash
qiaseq-srna-dedup \
  -i raw/sample.fq.gz \
  -o dedup/sample.qiaseq.umi.18-30.seq_umi.dedup.fq.gz \
  --sample sample \
  --workdir dedup_work/sample \
  --umicollapse-jar /path/to/umicollapse.jar \
  --threads 8 \
  --java-heap-gb 28
```

Example:

```bash
qiaseq-srna-dedup \
  -i ~/20260331_redo_Varroa_KD_sRNAseq/raw/N292_L1_1.fq.gz \
  -o ~/20260331_redo_Varroa_KD_sRNAseq/dedup/N292.qiaseq.umi.18-30.seq_umi.dedup.fq.gz \
  --sample N292 \
  --workdir ~/20260331_redo_Varroa_KD_sRNAseq/dedup_work/N292 \
  --umicollapse-jar ~/UMICollapse-1.0.0/umicollapse.jar \
  --threads 8 \
  --java-heap-gb 28
```

## Main Options

```text
-i, --input              Raw single-end FASTQ or FASTQ.GZ
-o, --output             Output deduplicated FASTQ.GZ
--sample                 Sample identifier used for logs and intermediates
--workdir                Working directory for logs and intermediate files
--umicollapse-jar        Path to UMICollapse JAR
--adapter                QIAseq adapter sequence
--adapter-substitutions  Maximum adapter substitutions accepted
--umi-length             Length of the UMI following the adapter
--min-length             Minimum retained insert length
--max-length             Maximum retained insert length
--spacing                Distance between synthetic coordinates
--threads                Number of samtools threads
--samtools-memory        Memory per samtools sort thread
--java-heap-gb           Java heap size for UMICollapse
--java-stack             Java thread stack size
--keep-intermediates     Keep synthetic BAM intermediate files
```

## Output

The main output is a deduplicated FASTQ.GZ file containing one representative read per deduplicated insert/UMI group.

Intermediate files and logs are written under `--workdir`.

Typical structure:

```text
dedup_work/sample/
├── logs/
├── trimmed/
└── intermediate files
```

## Pipeline Overview

The pipeline performs these steps:

1. Extract the QIAseq UMI from each read using `umi_tools extract`.
2. Filter retained insert sequences by length using `cutadapt`.
3. Group identical retained insert sequences.
4. Convert grouped reads to synthetic BAM coordinates.
5. Run UMICollapse on the synthetic BAM.
6. Convert the deduplicated result back to FASTQ.GZ.

## Important Logging Note

When piping `umi_tools extract` output into `cutadapt`, the FASTQ stream must contain only FASTQ records. This pipeline sends UMI-tools logging to stderr using `--log2stderr`, so log messages do not contaminate the FASTQ stream.

Without this, `cutadapt` may fail with an error like:

```text
Expected '>' at beginning of record
```

or the UMI-tools process may end with:

```text
BrokenPipeError: [Errno 32] Broken pipe
```

## Troubleshooting

If the pipeline fails during UMI extraction or length filtering, inspect:

```bash
cat dedup_work/sample/logs/sample.extract_filter.log
```

Check input FASTQ integrity:

```bash
gzip -t raw/sample.fq.gz
```

Check installed tool versions:

```bash
umi_tools --version
cutadapt --version
samtools --version
java -version
```

If UMICollapse fails, verify that `--umicollapse-jar` points to the correct `umicollapse.jar` file and that the requested Java heap size fits the available memory on the machine or cluster node.
## Default values
| Flag | Default | Description |
|------|---------|-------------|
| `--adapter` | `AACTGTAGGCACCATCAAT` | QIAseq adapter sequence used to identify the position of the UMI. |
| `--adapter-substitutions` | `2` | Maximum number of nucleotide substitutions permitted when searching for the adapter sequence. This allows the adapter to be detected despite sequencing errors. |
| `--umi-length` | `12` | Length (in nucleotides) of the Unique Molecular Identifier (UMI) immediately following the adapter sequence. |
| `--min-length` | `18` | Minimum insert length (nt) retained after trimming. Reads shorter than this are discarded. |
| `--max-length` | `30` | Maximum insert length (nt) retained after trimming. Reads longer than this are discarded. |
| `--spacing` | `100` | Distance (bp) between adjacent synthetic genomic coordinates in the artificial reference. This value must be greater than the maximum insert length to prevent overlaps between different synthetic loci. |
| `--threads` | `8` | Number of CPU threads used by **samtools** for sorting and BAM processing. |
| `--samtools-memory` | `2G` | Memory allocated to each **samtools sort** thread. Increasing this may improve sorting performance if sufficient RAM is available. |
| `--java-heap-gb` | `28` | Maximum Java heap size (GB) allocated to **UMICollapse**. Increase this when processing very large datasets. |
| `--java-stack` | `128M` | Java thread stack size. Larger values can help avoid stack overflow errors during UMICollapse processing. |
| `--keep-intermediates` | `False` (disabled) | If specified, intermediate synthetic BAM files are retained instead of being deleted after the pipeline completes. |
## License

Add your preferred license here.
