# Example Download Scripts

Standalone utilities for downloading chloroplast genomes from NCBI with rate limiting and metadata tracking.

## Scripts

### download_genbank_list.py

Simple batch downloader for GenBank files.

**Features:**
- Thread-safe rate limiting (0.5s between requests)
- Automatic retry with exponential backoff
- Cache checking to skip already downloaded files
- Progress reporting

**Usage:**
```bash
python download_genbank_list.py accessions.txt output_dir/ --email your@email.com
```

**Example:**
```bash
# Download 5 test genomes
python examples/scripts/download_genbank_list.py \
    examples/accession_lists/small_test.txt \
    downloaded_genomes/ \
    --email your@email.com
```

### download_with_metadata.py

Advanced downloader with metadata tracking and accession resolution.

**Features:**
- Thread-safe rate limiting (0.5s between requests)
- Automatic accession resolution via organism name search
- Comprehensive metadata logging (SHA256, size, source method)
- JSON and Markdown report generation
- Handles invalid/malformed accessions gracefully

**Usage:**
```bash
python download_with_metadata.py genome_list.txt output_dir/ --email your@email.com
```

**Input format (TSV):**
```
001	Arabidopsis thaliana	NC_000932
002	Oryza sativa	NC_001320
003	Invalid Example	NC_INVALID_123
```

**Example:**
```bash
# Download with metadata tracking
python examples/scripts/download_with_metadata.py \
    examples/accession_lists/small_test.txt \
    downloaded_with_metadata/ \
    --email your@email.com

# Check reports
cat downloaded_with_metadata/download_report.json
cat downloaded_with_metadata/download_report.md
```

## Rate Limiting

Both scripts enforce NCBI rate limits:
- Minimum 0.5 seconds between requests
- Thread-safe locking for parallel safety
- Automatic retry with exponential backoff

## Integration with cpvis

After downloading genomes, process them with cpvis:

```bash
# Download genomes
python examples/scripts/download_genbank_list.py \
    examples/accession_lists/common_species.txt \
    cache_dir/ \
    --email your@email.com

# Process with cpvis (using cache, no download)
cpvis render examples/accession_lists/common_species.txt \
    --from-accessions \
    --outdir outputs/ \
    --cache-dir cache_dir/ \
    --no-download \
    --jobs 4 \
    --report-json
```

## Notes

- Always provide a valid email address (NCBI requirement)
- Scripts create output directories automatically
- Downloaded files are saved as `{accession}.gbk`
- Check reports for resolution failures or errors
