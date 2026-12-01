# bsgenova

 = *bs-geno-nova* = *bs-genova*

An **accurate**, **robust**, and **fast** genotype caller for **bisulfite-converted** sequencing data for both single-cell and bulk samples, such (sc)WGBS, (sc)RRBS.

- bsgenova is precise and sensitive
- bsgenova is resistant against contaminative/low-quality data
- bsgenova is fast, consuming ~3 hours with 4 CPU cores for 30X human WGBS sample
- bsgenova is memory- and disk-efficient
- use bsextractor to extract methylation(C/G sites) and whole-genome (A/T/C/G sites) read coverage from bam file

## Examples

- call SNPs from ATCGmap file (with example data)  
`python ./bsgenova.py -i data/example.ATCGmap.gz -o output/example`

- call SNPs from bam file  
`python ./bsextractor.py -b /path/to/sample.bam -g /path/to/genome.fa --output-atcgmap - | python ./bsgenova.py -o output/sample`

- extract ATCGmap, CGmap, and bed files from bam file  
`python ./bsextractor.py -b /path/to/sample.bam -g /path/to/genome.fa --output-atcgmap sample.ATCGmap.gz --output-cgmap sample.CGmap.gz --output-bed sample.bed.gz`

- extract ATCGmap file for a subset of genome  
`python ./bsextractor.py -b /path/to/sample.bam -g /path/to/genome.fa --output-atcgmap sample.ATCGmap.gz --chr chr1,chr22 --start 1000000 --end 1100000`

## Installation and dependencies

- python >= 3.8
- numpy == 1.18.0 (locked environment)
- pysam == 0.18.0 (locked environment; required by both tools, including BGZF output)

The reproducible environment uses Python 3.8 and the versions in `uv.lock`.
On Linux (or inside WSL on Windows), run:

```sh
uv sync --frozen --python 3.8
mkdir -p output
uv run --frozen python bsgenova.py -i data/example.ATCGmap.gz -o output/example
```

To keep an existing environment and create a separate one, set
`UV_PROJECT_ENVIRONMENT=.venv-wsl` for both `uv sync` and `uv run`.
You can also install the dependencies using `pip` or `conda`.


## Optional accelerated gzip I/O

Install the `fastgzip` extra to enable the pinned `isal==1.7.2` backend:

```sh
uv sync --frozen --extra fastgzip --python 3.8
uv run --frozen --extra fastgzip python bsgenova.py -i data/example.ATCGmap.gz -o output/example
```

For the existing WSL environment, set `UV_PROJECT_ENVIRONMENT=.venv-wsl`
for both commands. Keep `bsio.py` alongside the two scripts when copying them.

Both tools accept `--gzip-backend auto|isal|stdlib`:

- `auto` (default): ISA-L if installed, otherwise standard-library gzip.
- `isal`: require ISA-L; fail with an installation hint if unavailable.
- `stdlib`: use the original gzip implementation and compression level 9.

The accelerator uses DEFLATE with a standard gzip wrapper and ISA-L level 2.
Levels are not equivalent to zlib's levels. It operates on streams, including
concatenated gzip members, rather than loading an entire genome into memory.
`bsgenova` accelerates ATCGmap input and `.snv.gz` output; `bsextractor`
accelerates its gzip outputs. VCF still uses HTSlib BGZF and remains indexable.

We evaluated libdeflate as well, but its Python whole-buffer interface is not
used for genome-sized gzip streams. See the [ISA-L Python documentation](https://python-isal.readthedocs.io/en/v1.7.2/)
and [libdeflate documentation](https://github.com/ebiggers/libdeflate).

On the same 999,950-row example, alternating three runs per backend gave:

| Processes | Standard gzip | ISA-L gzip |
| --- | --- | --- |
| 1 | 3.12 s | 2.58 s |
| 4 | 1.87 s | 1.34 s |

All decompressed records matched. The example `.snv.gz` grew from 118,762 to
146,844 bytes (about 24%); compression ratio depends on data. Use `stdlib`
when smaller gzip files matter more than speed. VCF compression is unchanged.
Compatibility tests cover standard gzip readers, concatenated members, empty
streams, truncated input, CRC corruption and the optional-dependency fallback.

## Performance

### For autosomes

![img](pic/fig2-ROC-chr-auto.svg)

### For chromosome X

![img](pic/fig3-ROC-chr-X.svg)

### Runtime optimization benchmark

The bundled `data/example.ATCGmap.gz` contains 999,950 rows. On the development
machine (Arch WSL, project/output on a Windows-mounted drive, Python 3.8.20,
NumPy 1.18.0), two runs per configuration gave:

| Processes | v1.1.1 | First optimization |
| --- | --- | --- |
| 1 | 17.3?42.9 s | 4.5?5.0 s |
| 4 | 5.9?6.7 s | 3.8?4.1 s |

A second optimization moves parsing/validation into workers and reduces
per-row Python work and temporary database commits. In a separate comparison,
versions were run alternately three times per configuration on the same input;
median end-to-end times were:

| Processes | First optimization | Second optimization | Time reduction |
| --- | --- | --- | --- |
| 1 | 4.58 s | 3.38 s | 26% |
| 4 | 3.98 s | 1.78 s | 55% |

All runs produced identical decompressed SNV/VCF content after excluding
run-specific date and command-line headers (sample name held constant).

A third optimization targets output-heavy workloads. A synthetic input of
100,000 sites, all called as variants, was run with four processes, alternating
versions three times. The median decreased from **5.20 s to 1.41 s** (73% less
time). Both SNV and VCF output hashes matched after excluding run-specific
headers. This synthetic result measures sorting/formatting throughput, not a
representative whole-genome variant rate. A matching three-run alternating
comparison on the ordinary 999,950-row example gave 3.38 s to 2.87 s with one
process and 1.98 s to 1.78 s with four processes; the gain is smaller than in
the output-heavy case and subject to run-to-run variation. The cache target adds up to roughly
64 MiB for SQLite pages, independently of the worker batch memory budget.

These timings include startup, input parsing, sorting and compression. They
are environment-dependent, especially temporary-file synchronization on the
mounted drive; they are not a whole-genome performance guarantee. The main
observed bottleneck was SQLite commit synchronization, not variant inference.
The temporary sorting database now skips durability journaling and fsyncs;
it is discarded on failure and never used as a recoverable result.

The example SNV/VCF output matches v1.1.1 after excluding run-specific header
metadata. A separate 10,000-site randomized comparison also produced identical
SNV and VCF records.

## Resource usage

<img src=pic/fig-resource-usage.svg width=60%>

## Parameters

|**parameter** | **type** | **description**| **defaults** |
|  ----  | ----  | ----  | ----  |
| `-i`, `--atcg-file` | `string` | an input `.ATCGmap[.gz]` file| read from `stdin` |
| `-o`, `--output-prefix` | `string` | prefix of output files; without `-o`, input `path/sample.ATCGmap.gz` produces `./sample.snv.gz` and `./sample.vcf.gz` in the current directory | prefix of output files; bsgenova will not create directory automatically |
|`--sample-name`|`string`|the sample name used in vcf file. | use the basename of output specified by `--output-prefix` or derived from input ATCGmap file name|
|`-m`, `--mutation-rate`| `float` | mutation rate that a haploid base is different with reference base |0.001 |
|`-e`, `--error-rate` | `float` |error rate a base is mis-detected due to sequencing or mapping | 0.03|
|`-c`, `--methy-cg` |`float` | Cytosine methylation rate of CpG-context | 0.6|
|`-n`, `--methy-ch` |`float` |Cytosine methylation rate of non-CpG-context | 0.01|
|`-d`, `--min-depth` |`float` | sites with coverage depth less than minimal depth will be skipped | 10|
|`-p`, `--pvalue` |`float` | *p*-value threshold (the *p*-value is actually posterior probability) |0.01|
|`--shrink-depth` |`integer` | sites with coverage larger than this value will be shrunk by a square-root transform | 60|
|`--batch-size` |`integer` | a batch of genomic sites will be processed at the same time |10000|
|`-P`, `--num-process` |`integer` | number of processes in parallel |4|
|`--pool-lower-num` |`integer` | retained for command-line compatibility; no longer used by the bounded task queue |10|
|`--pool-upper-num` |`integer` | upper number of batches in memory pool per process |30|
|`--gzip-backend` |`string` | gzip input and SNV output backend: auto, isal, or stdlib; VCF remains BGZF |auto|
|`--input-coordinate-base` |`integer` | input ATCGmap coordinates: 0 or 1; VCF and SNV output are always 1-based |1|
|`--reference-fai` |`string` | optional FASTA index providing contig order, lengths, and coordinate validation | none |
|`-h`, `--help` | | show this help message and exit ||

## Parameter selection

- `-m`, `--mutation-rate`, mutation rate that a haploid base is different with reference base. The genome-wide mutation rate of normal organism is about 0.001. For samples with abnormal genome, it can be set larger.
- `-e`, `--error-rate`, error rate a base is mis-detected due to sequencing or mapping. The error rate for bisulfite sequencing samples is usually 1% ~ 5%. If the data is of lower quality for some reasons, set it larger to avoid false positives.
- `-c`, `--methy-cg` and `-n`, `--methy-ch`, Cytosine methylation rates of CpG-context and non-CpG-context cytosines, respectively. The cytosines methylation levels are the **observed values from sequencing samples without any correction**, such as incomplete and over conversion. For mammal genomes of body cells, it is usually 60% ~ 80% and 1% ~ 5%, respectively. For sperms, the genome is hyper-methylated; for oocytes, the genome is hypo-methylated; for embryos and plants, there are significant methylation of non-CpG cytosines.
- `-d`, `--min-depth`, sites with coverage depth less than minimal depth will be skipped. 10 conventionally. For samples with less sequencing depth, it can be set lower say 6.
- `-p`, `--pvalue`, *p*-value threshold (the *p*-value is actually posterior probability). For samples sequenced deeply, it can be set smaller, say 0.001 or smaller, otherwise, set it larger, say 0.01, 0.05, by default 0.01.

## Input

an `ATCGmap` file, extracted by `bsextractor`, `bsseeker2/3` or `cgmaptools` from alignment `bam` file

|**column** | description|
|  ----  | ----  |
|1-3| chromosome, reference base, position|
|4-5| CpG context, two-nucleotide context|
|6-10| read counts of ATCGN mapped on Watson strand|
|11-15| read counts of ATCGN mapped on Crick strand|
|16| methylation level |

The columns 5, 10, 15, and 16 are not used in bsgenova thus can be arbitrarily filled.

an example

```
chr1	C	10467	CG	CG	0	1	0	0	0	1	0	68	0	0	0.00
chr1	G	10468	CG	CG	0	1	0	0	0	0	33	0	0	0	nan
chr1	C	10469	CG	CG	0	0	0	1	0	0	0	18	0	0	nan	
chr1	G	10470	CG	CG	0	0	0	1	0	18	0	0	8	0	0.31
chr1	G	10471	CHG	CC	0	0	1	0	0	0	0	38	0	0	nan
chr1	T	10472	--	--	0	0	0	1	0	1	0	2	8	0	nan
```

## Output

The .snv file is equivalent to .vcf file.

### .snv file

|**column** | description|
|  ----  | ----  |
|1| chromosome|
|2| position|
|3| reference base|
|4| posterior probability of not a SNV (different from reference)|
|5| max posterior probability|
|6-7| posterior probability of a homozygote/heterozygote  |
|8-11| posterior allele frequencies of A,T,C, and G, respectively |
|12-13| coverage depths of Watson and Crick strands, respectively|

an example

```
1	1023917	G	4.56e-27	1.00e+00	9.98e-14	1.00e+00	1.88e-20	6.71e-09	5.00e-01	5.00e-01	20	13
1	1023921	C	3.26e-53	9.97e-01	9.97e-01	2.64e-03	1.32e-03	9.31e-09	7.28e-07	9.99e-01	20	13
1	1024083	A	1.43e-16	8.29e-01	8.29e-01	1.71e-01	8.56e-02	3.86e-06	3.86e-06	9.14e-01	10	8
1	1024085	C	2.30e-09	1.00e+00	1.00e-04	1.00e+00	4.59e-10	5.00e-01	5.00e-01	4.59e-10	12	8
1	1024093	C	1.79e-18	1.00e+00	1.26e-10	1.00e+00	5.00e-01	1.99e-06	5.00e-01	4.72e-14	13	8
1	1024131	C	8.62e-06	9.25e-01	7.54e-02	9.25e-01	8.84e-08	5.38e-01	4.62e-01	8.84e-08	15	4
```

### .vcf file

Output depths (`DP`, `DPW`, `DPC`, and the depth columns in `.snv`) are raw
A/T/C/G read counts before depth shrinking. `--min-depth` also uses raw depth;
the square-root transform affects only model likelihoods.

`GT` is the maximum-posterior genotype, and `GQ` measures confidence in that
same genotype. `GQH` measures confidence in the homozygous or heterozygous
class of the called `GT`, using the posterior mass of the opposite class as
the error probability. `ALT` always includes the non-reference alleles in
`GT`, in addition to alleles with posterior frequency above 0.05.

VCF is written as BGZF-compressed `.vcf.gz`; `.snv.gz` remains gzip-compressed.
Both outputs are globally sorted, even if input rows are out of order.
With `--reference-fai`, contigs follow the FAI order and include their lengths
in the VCF header. Otherwise, observed contigs are declared without invented
lengths and sorted lexicographically (for example, `chr1`, `chr10`, `chr2`).
Positions within each contig are sorted numerically; duplicate positions are
preserved in input order.

`--keep-order` is deprecated and omitted from help. Legacy invocations with
`True` or `False` emit a warning; neither value disables sorting.

Records with `QUAL < 30` receive `FILTER=q30`; other records receive `PASS`.
The `--pvalue` threshold controls which variants are emitted independently of
this filter label. Low-quality variants remain in the file with their label.

Input coordinates default to 1-based. When using ATCGmap generated with
`bsextractor.py --coordinate-base 0`, pass `--input-coordinate-base 0` to
`bsgenova.py`. Coordinate conventions cannot be inferred reliably from data;
VCF and SNV positions are always converted to 1-based. Invalid coordinates
are rejected; the optional FAI additionally rejects unknown contigs and
positions beyond contig lengths.

Sorting uses temporary disk space in the output directory, proportional to
variant output size. Final files are staged until processing and compression
complete. Existing `.tbi`/`.csi` indexes are removed when replacing the VCF,
because they refer to the previous file. Build a fresh index for region access:

```sh
tabix -p vcf output/sample.vcf.gz
```

Index creation is not automatic; sequential reading does not require one.

Historical format example from version 1.0.0 (values are not a version 1.1 regression baseline)

```
##fileformat=VCFv4.4
##fileDate=20240901-07:30:08
##source=bsgenova (version 1.0.0): ./bsgenova.py -i ./data/example.ATCGmap.gz -o output/example --sample-name s1
##INFO=<ID=NS,Number=1,Type=Integer,Description="Number of Samples with Data">
##INFO=<ID=DP,Number=1,Type=Integer,Description="Total Read Depth">
##INFO=<ID=DPW,Number=1,Type=Integer,Description="Read Depth of Watson Strand">
##INFO=<ID=DPC,Number=1,Type=Integer,Description="Read Depth of Crick Strand">
##INFO=<ID=AF,Number=A,Type=Float,Description="Allele Frequency">
##FILTER=<ID=q30,Description="Quality<30">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype Quality. the Phred score -10*log10 (1 -  max posterior probability). If you do not want ambiguous results, filter sites with low GQ values.">
##FORMAT=<ID=GQH,Number=1,Type=Integer,Description="Genotype Quality of homozygote/heterozygote.In some cases of single-stranded converge, we are sure there is a SNV, but we can not determine the genotype. So, we express the GQH as the Phred score -10*log10 (1 - posterior probability of homozygote/heterozygote), to indicate the quality of homozygote/heterozygote. This is somewhat different with SNV calling from WGS data.">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Total Read Depth">
##FORMAT=<ID=DPW,Number=1,Type=Integer,Description="Read Depth of Watson Strand">
##FORMAT=<ID=DPC,Number=1,Type=Integer,Description="Read Depth of Crick Strand">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	s1
1	1023917	.	G	C	263	PASS	NS=1;DP=33;DPW=20;DPC=13;AF=0.500	GT:GQ:GQH:DP:DPW:DPC	0/1:79:263:33:20:13
1	1023921	.	C	G	525	PASS	NS=1;DP=33;DPW=20;DPC=13;AF=0.999	GT:GQ:GQH:DP:DPW:DPC	1/1:26:525:33:20:13
1	1024083	.	A	G	158	PASS	NS=1;DP=18;DPW=10;DPC=8;AF=0.914	GT:GQ:GQH:DP:DPW:DPC	1/1:8:158:18:10:8
1	1024085	.	C	T	86	PASS	NS=1;DP=20;DPW=12;DPC=8;AF=0.500	GT:GQ:GQH:DP:DPW:DPC	0/1:40:86:20:12:8
1	1024093	.	C	A	177	PASS	NS=1;DP=21;DPW=13;DPC=8;AF=0.500	GT:GQ:GQH:DP:DPW:DPC	0/1:54:177:21:13:8
1	1024131	.	C	T	51	PASS	NS=1;DP=19;DPW=15;DPC=4;AF=0.538	GT:GQ:GQH:DP:DPW:DPC	0/1:11:51:19:15:4
```

# bsextractor

## Parameters

|**parameter** | **type** | **description**| **defaults** |
|  ----  | ----  | ----  | ----  |
|`-b/--bam-file`|`string`|an input .bam file|required|
|`-g/--reference-genome`|`string`|genome reference .fa file with index (.fai) in the same path|required|
|`--output-atcgmap`|`string`|output of ATCGmap file, `-`for `stdout`||
|`--output-cgmap`|`string`|output of CGmap file, `-`for `stdout`|||
|`--output-bed`|`string`|output of bedgraph file, `-`for `stdout`||
|`--chr`|`string`|chromosomes/contigs, use `,` to separate, ie `chr1,chr2`|all|
|`--start`|`integer`|start coordinate of chromosomes/contigs|0|
|`--end`|`integer`|end coordinate of chromosomes/contigs|math.inf|
|`--batch-size`|`integer`|batch size of genomic intervals|2_000_000|
|`--swap-strand`|`logical`|swap read counts on two strands, true/false, or yes/no|no|
|`--base-quality`|`integer`|base sequencing quality threshold|0|
|`--read-quality`|`integer`|read mapping quality threshold|0|
|`--coordinate-base`|`integer`|0/1-based coordinate of output|1|
|`--gzip-backend`|`string`|gzip output backend: auto, isal, or stdlib|auto|

## Outputs

Each of the following is optional

- `ATCGmap` file, containing coverage information of all genomic sites
- `CGmap` file, containing coverage information of C/G
- `bedgraph` file, containing methylation levels of CG-context sites. Coordinates are always 0-based, half-open, independently of `--coordinate-base` (which controls ATCGmap/CGmap).

# Citation

Feng Y, Gao F. **bsgenova: an accurate, robust, and fast genotype caller for bisulfite-sequencing data.** *BMC Bioinformatics*. 2024;25(1):206. Published 2024 Jun 5. doi:10.1186/s12859-024-05821-7


## Regression tests

Run in an environment with the project dependencies installed:

```sh
python -m unittest discover -s test -v
```

Tests cover batch boundaries, genotype and quality consistency, raw depths,
empty batches, failure handling, truncated input, bedGraph coordinates using
a synthetic indexed BAM and FASTA, global sorting, BGZF reading and tabix
indexing, reference contig metadata, coordinate conversion, and VCF filtering.

## Logic audit and test coverage

Run the complete suite in the locked environment:

```sh
uv run --frozen --extra fastgzip python -m unittest discover -s test -v
```

The audit suite contains 51 tests, with additional parameterized subcases:

| Test module | Coverage |
| --- | --- |
| `test_model.py` | Independent scalar posterior oracle, all ten genotypes, reference bases and contexts, zero probabilities, parameter bounds, Phred scores, depth shrinking and integer overflow |
| `test_extractor.py` | Synthetic indexed BAM/FASTA, Watson/Crick counts, strand swap, quality/FLAG filters, CG/CHG/CHH, reference edges, coordinates, chunk invariance and extraction-to-indexed-VCF pipeline |
| `test_regressions.py` | Batch completeness, raw depth, GT/GQ/GQH, global sorting, FAI order, duplicate positions, empty results, BGZF reading and tabix queries |
| `test_compression.py` | Both gzip backends, optional dependency fallback, CRC/truncation errors, empty/concatenated members and BGZF input |
| `test_io_safety.py` | Path aliases (including links), publication rollback, index preservation, stdin ownership and line endings |
| `test_cli.py` | CLI rejection, preservation of existing results, spawn multiprocessing and abrupt worker death |

The 999,950-row example retains the same 5,484 variant records under default
parameters after this audit (excluding run-specific VCF header metadata).
This is software validation, not a claim of biological accuracy for every
library preparation or aligner.

### Input and failure behavior

Probabilities must be finite and in [0,1], with `mutation-rate + error-rate < 1`
and `pvalue > 0`. Depth thresholds, batch sizes and process counts must be
positive. Exact zero methylation/error/mutation settings are handled explicitly;
observations impossible under the chosen model cause an error. Read depths
must fit the VCF signed 32-bit Integer range. Accepted context labels are
`CG`, `CH`, `CHG`, `CHH` and `--`.

The extractor requires an indexed BAM and at least one output. Unknown requested
FASTA contigs and conflicting BAM/FASTA lengths are errors; reference contigs
absent from the BAM are treated as having no coverage. Primary coverage excludes
unmapped, duplicate, secondary, supplementary and QC-failed reads, then applies
the mapping/base-quality thresholds. bedGraph values are integer percentages
rounded down using integer arithmetic, avoiding floating-point off-by-one errors.

File outputs are staged, and ordinary publication errors restore previous files
and indexes. Multi-file replacement is not a crash/power-loss atomic transaction.
If restoration itself fails, backup locations are reported and retained. Stdout
is streamed and cannot be rolled back; use shell pipeline error handling (for
example, `set -o pipefail` in Bash) when connecting the tools.

### Model choices requiring separate scientific review

The scalar oracle intentionally checks the existing observation approximation
and prior weights. It does not replace them with a different biological model.
The legacy prior uses `p=(mutation_rate + error_rate)/3` and assigns `p?` to
non-reference heterozygotes as well as non-reference homozygotes. An independent
unordered two-allele construction would give non-reference heterozygotes `2p?`.
This difference is retained for compatibility and needs an explicit model
decision before changing calls. The [original paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC11151569/)
describes the Bayesian diploid framework but does not provide a full table of
these implemented diploid weights in its main text.

Watson/Crick grouping still follows BAM `is_reverse` (optionally swapped), not
aligner-specific bisulfite tags or mate-of-origin inference. Verify this convention
for the library/aligner, particularly paired-end or non-directional data. The
current tests validate that documented grouping, not every aligner's conventions.

## Updates

### Version 1.2

Released 2026-12-01 (package version `1.2.0`, Git tag `v1.2`).
Validated with 51 tests and unchanged default calls on the bundled million-row example.

- Handle zero-probability model boundaries without `0 * log(0)` NaNs; reject
  impossible observations and invalid/non-finite parameters explicitly.
- Correct CpG detection at reference edges/unknown flanks and exact integer
  bedGraph percentages; exclude supplementary alignments from primary coverage.
- Validate input/output path conflicts, input schemas, VCF depth ranges and
  reference/BAM consistency. Preserve stdin/stdout and close owned resources.
- Roll back ordinary output publication errors, including old VCF indexes, and
  report abrupt worker exits instead of waiting indefinitely.

- Add optional ISA-L acceleration for streaming gzip compression/decompression
  in both tools, with automatic standard-library fallback. VCF remains BGZF.

- Parse input once into typed batches inside worker processes instead of
  repeatedly converting text or serializing all parsing in the main process.
- Convert and validate read counts in batches, validate contig names once per
  batch, and read input in chunks without dropping boundary rows.
- Filter low-depth/reference-N rows before model work and compute GQ in batches.
- Sort ALT alleles in batches and format VCF records using Python scalars.
- Use 64 KiB pages and a roughly 64 MiB page-cache target for the disposable
  sorting database to reduce small disk operations on mounted filesystems.
- Avoid durable transaction synchronization for the disposable sorting database;
  commit the temporary database once per run; final outputs still use staged replacement.
- Default BLAS to one thread per worker to avoid nested parallelism. Explicit
  `OPENBLAS_NUM_THREADS`, `OMP_NUM_THREADS`, or `MKL_NUM_THREADS` settings are
  respected. Use `-P` to control worker processes.

### Version 1.1.1

- Always sort VCF and SNV output by contig and numeric position, including
  unsorted input and stdin. `--keep-order` is deprecated and ignored.
- Write VCF as BGZF, declare contigs, and mark records with `QUAL < 30` as `q30`.
- Support explicit zero-based input conversion and optional reference FAI
  validation. Stage outputs until processing completes successfully.
- Remove stale VCF indexes when replacing output; rebuild indexes with tabix.
- Require `pysam` for both tools. `.vcf.gz` now uses BGZF; `.snv.gz` remains gzip.

Validation: 12 regression tests, plus BGZF reading, sorting, filtering and
indexed region queries on the bundled K562 example.

### Version 1.1

This release fixes output correctness and failure handling:

- Preserve every input row across batch boundaries and skip blank lines.
- Call the maximum-posterior genotype consistently in `GT` and `GQ`.
- Calculate `GQH` from the posterior probability of the called genotype's
  homozygous/heterozygous class, independently of variant `QUAL`.
- Report raw read depths and apply `--min-depth` before depth shrinking.
- Handle batches without variants in single-process mode.
- Propagate worker and input-reading errors instead of silently producing
  incomplete results; close output files on failure.
- Write bedGraph intervals using 0-based, half-open coordinates.

Re-run previous analyses to obtain corrected results. Use results only after
the command exits successfully.
