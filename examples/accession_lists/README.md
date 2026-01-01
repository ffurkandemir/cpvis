# Example Accession Lists

This directory contains example accession lists for testing cpvis batch processing.

## Files

### small_test.txt
A small test set of 5 well-annotated chloroplast genomes for quick testing.

### common_species.txt
A curated list of 20 commonly studied plant chloroplast genomes.

### diverse_plants.txt
A diverse set of 50 chloroplast genomes representing major plant lineages.

## Usage

### Basic batch processing
```bash
cpvis render examples/accession_lists/small_test.txt \
    --from-accessions \
    --outdir outputs/ \
    --cache-dir cache/ \
    --report-json
```

### Parallel processing
```bash
cpvis render examples/accession_lists/common_species.txt \
    --from-accessions \
    --outdir outputs/ \
    --jobs 4 \
    --timeout 30 \
    --report-json
```

### With size filtering
```bash
cpvis render examples/accession_lists/diverse_plants.txt \
    --from-accessions \
    --outdir outputs/ \
    --jobs 4 \
    --min-genome-length 80000 \
    --max-genome-length 200000 \
    --report-json
```

## Download Scripts

See `examples/scripts/` for standalone download utilities:
- `download_genbank_list.py` - Simple batch downloader
- `download_with_metadata.py` - Advanced downloader with metadata tracking and accession resolution
