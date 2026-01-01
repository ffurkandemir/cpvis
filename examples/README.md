# cpvis Examples

Example files and utilities for cpvis chloroplast genome visualization.

## Directory Structure

```
examples/
├── genomes/              # Sample chloroplast genomes (GenBank format)
├── accession_lists/      # Example accession lists for batch processing
├── scripts/              # Standalone download utilities
├── default_whitelist.txt # Default gene whitelist for labeling
└── sample.gbk            # Small test genome
```

## Quick Start

### Single Genome Visualization

```bash
# Visualize a sample genome
cpvis render examples/sample.gbk --out sample.svg

# With boundary report
cpvis render examples/genomes/NC_000932_1.gbk \
    --out arabidopsis.svg \
    --report boundaries.tsv
```

### Batch Processing - Directory Mode

```bash
# Process all genomes in directory
cpvis render examples/genomes/ \
    --outdir batch_outputs/ \
    --jobs 4 \
    --report-json

# Results will be in:
# - batch_outputs/svgs/        (SVG files)
# - batch_outputs/reports/     (TSV + batch reports)
```

### Batch Processing - Accession List Mode

```bash
# Small test (5 genomes)
cpvis render examples/accession_lists/small_test.txt \
    --from-accessions \
    --outdir test_outputs/ \
    --cache-dir cache/ \
    --report-json

# Common species (20 genomes) with parallel processing
cpvis render examples/accession_lists/common_species.txt \
    --from-accessions \
    --outdir outputs/ \
    --cache-dir cache/ \
    --jobs 4 \
    --timeout 30 \
    --report-json
```

## Accession Lists

Pre-curated lists for testing and demonstration:

- **small_test.txt** (5 genomes) - Quick testing
- **common_species.txt** (20 genomes) - Well-studied species
- **diverse_plants.txt** (50 genomes) - Major plant lineages

See `accession_lists/README.md` for detailed usage.

## Download Scripts

Standalone utilities for downloading genomes from NCBI:

- **download_genbank_list.py** - Simple batch downloader
- **download_with_metadata.py** - Advanced downloader with metadata tracking

See `scripts/README.md` for usage examples.

## Sample Genomes

Pre-downloaded genomes in `genomes/`:

| Accession | Species | Size |
|-----------|---------|------|
| NC_000932_1 | Arabidopsis thaliana | 154 kb |
| NC_001320_1 | Oryza sativa | 135 kb |
| NC_001666 | Zea mays | 140 kb |
| NC_001879_2 | Nicotiana tabacum | 156 kb |
| NC_002202 | Spinacia oleracea | 151 kb |
| NC_005353_1 | Atropa belladonna | 157 kb |
| NC_011163_1 | Cicer arietinum | 125 kb |
| NC_037507_1 | Coffea arabica | 156 kb |

## Custom Whitelists

Edit `default_whitelist.txt` to customize which genes are labeled:

```bash
# Use custom whitelist
cpvis render examples/genomes/NC_000932_1.gbk \
    --out custom.svg \
    --whitelist my_genes.txt
```

## Integration Workflow

Complete workflow from download to visualization:

```bash
# 1. Download genomes with metadata
python examples/scripts/download_with_metadata.py \
    examples/accession_lists/small_test.txt \
    downloaded/ \
    --email your@email.com

# 2. Process with cpvis
cpvis render downloaded/genomes/ \
    --outdir visualizations/ \
    --jobs 2 \
    --report-json \
    --min-genome-length 80000 \
    --max-genome-length 200000

# 3. Check results
cat visualizations/reports/batch_report.md
ls visualizations/svgs/
```

## Notes

- Genomes are downloaded to `cache/` by default
- Use `--no-download` to work only with cached files
- Batch reports include JSON and Markdown formats
- Size filtering helps focus on plastomes (50-200 kb typical range)
