# cpvis

**Chloroplast Genome Circular Map Visualizer**

A command-line tool for generating circular maps of chloroplast genomes with LSC/SSC/IR boundary reports. Designed for batch processing and HPC environments with consistent visual styling.

## Why cpvis?

cpvis focuses on:

| Feature | cpvis Advantage |
|---------|-----------------|
| **Batch Processing** | Process directories and accession lists with parallel execution |
| **HPC-Ready** | SLURM-compatible with timeout handling and consolidated reports |
| **Boundary Confidence** | Reports `annotated`/`detected`/`unknown` status with confidence levels |
| **Robust Parsing** | Handles malformed annotations, split features, trans-splicing (rps12) without crashing |
| **Deterministic Output** | Same input → same SVG for reproducibility |

The visualization includes automated batch processing and consistent styling for all outputs.

## Features

- **Consistent visual style** - Single unified appearance for all outputs
- **Batch processing** - Directories, recursive search, accession lists
- **Multiple formats** - GenBank, EMBL, FASTA+GFF3
- **Circular visualization** - CDS arrows, tRNA/rRNA blocks, region bands
- **Optional GC track** - Sliding window visualization (default: on)
- **Enhanced boundary reports** - TSV with confidence, detection method, wrap handling
- **Smart labeling** - Deduplication, priority-based collision resolution
- **Trans-splicing aware** - Detects rps12 and other split features
- **Parallel execution** - Multi-job support for HPC environments
- **Robust download** - NCBI fallback resolution for ambiguous accessions

## Installation

```bash
# pip
pip install cpvis

# conda (recommended)
conda install -c conda-forge cpvis

# From source
git clone https://github.com/ffurkandemir/cpvis.git
cd cpvis && pip install -e .
```

## Quick Start

### Single Genome

```bash
# Basic usage
cpvis render input.gbk --out chloroplast.svg

# With boundary report
cpvis render input.gbk --out map.svg --report boundaries.tsv

# With IR detection (auto mode)
cpvis render input.gbk --out map.svg --ir auto --report boundaries.tsv
```

### Batch Processing - Directory

```bash
# Process all GenBank files in a directory
cpvis render genomes_folder/ --outdir outputs/

# Recursive search with custom patterns
cpvis render genomes_folder/ --recursive --pattern "*.gb,*.gbk" --outdir outputs/

# Parallel processing with 4 jobs
cpvis render genomes_folder/ --recursive --jobs 4 --outdir outputs/

# With timeout (15s default) and JSON report
cpvis render genomes_folder/ --jobs 4 --timeout 15 --report-json --outdir outputs/

# With preflight validation (filter by size)
cpvis render genomes_folder/ --jobs 4 \\
    --min-genome-length 80000 \\
    --max-genome-length 300000 \\
    --outdir outputs/

# With salvage mode (auto-retry on annotation errors)
cpvis render genomes_folder/ --jobs 4 \\
    --salvage-on-invariant \\
    --outdir outputs/
```

### Batch Processing - Accession List

```bash
# Create accession list (accessions.txt):
# NC_000932
# NC_001320
# NC_005353

# Process accession list
cpvis render accessions.txt --outdir outputs/ --jobs 4

# With caching
cpvis render accessions.txt --outdir outputs/ --cache-dir ~/.cpvis_cache --jobs 4

# Use cached files only (no download)
cpvis render accessions.txt --no-download --cache-dir ~/.cpvis_cache --outdir outputs/
```

### SLURM Example

```bash
#!/bin/bash
#SBATCH --job-name=cpvis_batch
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=02:00:00

cpvis render accessions.txt \\
    --outdir /scratch/user/cpvis_output \\
    --jobs 16 \\
    --timeout 60 \\
    --min-genome-length 80000 \\
    --max-genome-length 300000 \\
    --salvage-on-invariant \\
    --report-json \\
    --cache-dir /scratch/user/cpvis_cache

# Batch report will be at: /scratch/user/cpvis_output/reports/batch_report.md
```

## Preflight Validation

cpvis performs genome-independent validation before processing:

```bash
# Default: skip genomes outside 10kb-2Mb range
cpvis render genomes/ --outdir results/

# Custom thresholds
cpvis render genomes/ \\
    --min-genome-length 50000 \\
    --max-genome-length 500000 \\
    --outdir results/

# Continue processing even if preflight fails (add warning)
cpvis render genomes/ \\
    --no-skip-on-preflight-fail \\
    --outdir results/
```

## Salvage Mode

When annotation-based IR detection fails invariant checks, salvage mode attempts de novo detection:

```bash
# Enable salvage mode (strict by default)
cpvis render genomes/ \\
    --salvage-on-invariant \\
    --outdir results/

# In batch reports, salvaged genomes show:
# status: success
# notes: warn:annotation_invariant_failed_salvaged
```

## Status Values

Batch processing reports use these status values:

- **success**: Output generated successfully
- **error**: Invariant or detection error (data quality issue)
- **failed**: Unexpected exception (software issue)
- **skipped**: Preflight validation failed (e.g., genome too large/small)
- **timeout**: Processing exceeded timeout threshold
- **unresolved**: Accession not found or download failed

## CLI Options

```
cpvis render INPUT [OPTIONS]

Input Options:
  INPUT                       GenBank file, directory, or accession list (.txt)
  --gff PATH                  GFF3 annotation (for FASTA input, single mode only)

Output Options:
  --out, -o PATH              Output file (single mode) [default: derived from input]
  --outdir PATH               Output directory (batch mode) [default: outputs]
  --format, -f TEXT           Output format: svg, pdf, png [default: svg]
  --per-genome-dir            Create subdirectory per genome in batch mode

Batch Processing:
  --recursive                 Recursive directory search
  --pattern TEXT              File patterns (comma-separated) [default: *.gb,*.gbk,*.genbank]
  --jobs, -j INTEGER          Parallel jobs [default: 1]
  --timeout INTEGER           Per-genome timeout in seconds [default: 15]

Preflight Validation:
  --min-genome-length INT     Minimum genome length (bp) [default: 10000]
  --max-genome-length INT     Maximum genome length (bp) [default: 2000000]
  --skip-on-preflight-fail    Skip genomes that fail preflight [default: True]
  --salvage-on-invariant      Retry with de novo detection on annotation errors [default: False]

Accession Mode:
  --from-accessions           Treat .txt as accession list
  --cache-dir PATH            Cache directory for downloads [default: outdir/cache]
  --no-download               Use only cached files, skip download

IR Detection:
  --ir TEXT                   IR mode: auto|annotation|detect|off [default: auto]
  --report, -r PATH           Boundary report TSV (single mode)
  --report-json               Generate JSON report (batch mode)

Visualization:
  --gc-track / --no-gc-track  Show GC content [default: True]
  --size INTEGER              Canvas size in pixels [default: 800]
  --preset TEXT               Figure preset: journal, a4, poster
  --legend / --no-legend      Show legend [default: True]
  --title TEXT                Custom title (single mode)
  --provenance                Add provenance footer

Other:
  --force                     Force overwrite/re-download
  --validate-only             Only validate, no render
  --cite                      Show citation info
  --version                   Show version
```

## Visual Style and Color Palette

The visualization uses a consistent, colorblind-friendly palette across all outputs:

### Functional Color Categories

- **Photosystem I**: `#02662E` (psa genes)
- **Photosystem II**: `#348928` (psb genes)
- **Cytochrome b/f**: `#6EC529` (pet genes)
- **ATP synthase**: `#97BE0E` (atp genes)
- **RubisCO large subunit**: `#21A131` (rbcL)
- **NADH dehydrogenase**: `#005F7F` (ndh genes)
- **RNA polymerase**: `#005F99` (rpo genes)
- **Ribosomal proteins (SSU)**: `#017F92` (rps genes)
- **Ribosomal proteins (LSU)**: `#0188A8` (rpl genes)
- **ClpP protease**: `#7F7F7F` (clpP)
- **Other proteins**: `#7F7F7F` (other coding sequences)
- **Hypothetical proteins**: `#A9A9A9` (hypothetical/conserved)
- **Ribosomal RNAs**: `#E3021D` (rrn genes)
- **Transfer RNAs**: `#F8534C` (trn genes)

The legend is automatically generated and sorted consistently across all outputs.

For detailed information about visual hierarchy, layers, and customization options, see the [Rendering Style Guide](RENDERING_GUIDE.md).

## IR Detection Logic

IR detection follows a strict priority:

1. **Annotation**: If `IRA`, `IRB` features exist (and mode is `auto` or `annotation`), use them.
2. **rRNA Anchor**: Attempts to find pairs of canonical rRNA genes (`rrn16`, `rrn23`, `rrn4.5`, `rrn5`) to anchor the Inverted Repeat regions.
3. **K-mer Fallback**: If anchors fail (missing or non-homologous), falls back to a seed-and-extend K-mer approach.

## Batch Report

Batch processing generates consolidated reports in `outputs/reports/`:

- `batch_report.md` - Human-readable Markdown report (always generated)
- `batch_report.json` - Machine-readable JSON report (with --report-json)

Report includes:

- Summary statistics (total, success, failed, resolved, downloaded)
- Per-genome details (status, IR length, detection method, confidence, timing)
- **Slowest processing** (top 5 slowest genomes with timing and size info)
- Unresolved/skipped accessions with reasons
- Linearized segment notation for wrapped regions

### Status Values in Reports

- `success`: Output generated, IR detection successful
- `error`: Input parsed but invariant/detection error (data quality issue)
- `failed`: Unexpected exception during processing
- `skipped`: Preflight validation failed (genome size out of range)
- `timeout`: Processing exceeded timeout threshold
- `unresolved`: Accession not found or download error

## Boundary Report (Single Mode)

The `--report` option generates an enhanced TSV for single genome mode:

```
Field                Value
genome_name          NC_000932
status               detected
confidence           medium
detection_method     rrn_anchor
IRa_start            83371
IRa_end              109469
IRa_length           26099
IRa_wraps            no
IRb_start            128580
IRb_end              154678
IRb_length           26099
IRb_wraps            yes
IRb_linearized_segments  [128580, 154478) and [0, 200)
...
```

## Citation

```bash
cpvis --cite
```

```bibtex
@software{cpvis,
  title = {cpvis: Chloroplast Genome Circular Map Visualizer},
  author = {Demir, Furkan},
  url = {https://github.com/ffurkandemir/cpvis},
  version = {0.1.0}
}
```

## License

MIT License - see [LICENSE](LICENSE)

## Author

Furkan Demir ([@ffurkandemir](https://github.com/ffurkandemir))
