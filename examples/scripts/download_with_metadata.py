#!/usr/bin/env python3
"""
Advanced GenBank downloader with accession resolution and metadata tracking.

Features:
- Downloads GenBank files from a TSV list (index, organism, accession)
- Resolves invalid accessions by searching organism name + "chloroplast"
- Thread-safe rate limiting (0.5s between NCBI requests)
- Comprehensive metadata logging (source, resolution method, size, sha256)
- JSON and Markdown report generation
- Retry logic with exponential backoff

Usage:
    python download_with_metadata.py genome_list_100.txt outputs/ --email your@email.com
"""

import argparse
import hashlib
import json
import re
import sys
import time
import threading
from dataclasses import dataclass, asdict
from datetime import datetime
from pathlib import Path
from typing import List, Optional, Tuple

try:
    from Bio import Entrez
except ImportError:
    print("ERROR: BioPython not installed. Install with: pip install biopython", file=sys.stderr)
    sys.exit(1)


# Rate limiting globals
_rate_limit_lock = threading.Lock()
_last_request_time = 0.0
_MIN_REQUEST_INTERVAL = 0.5  # seconds


@dataclass
class GenomeEntry:
    """Input genome entry from TSV."""
    index: str
    organism: str
    accession: str


@dataclass
class DownloadResult:
    """Result of a single genome download."""
    index: str
    organism: str
    original_accession: str
    resolved_accession: Optional[str]
    status: str  # success, failed, unresolved
    source_method: str  # accession, name-search, unresolved
    resolution_note: str
    timestamp: str
    file_path: Optional[str]
    file_size_bytes: Optional[int]
    sha256: Optional[str]
    error_message: Optional[str]


def _rate_limit():
    """Enforce minimum time between NCBI requests (thread-safe)."""
    global _last_request_time
    with _rate_limit_lock:
        current_time = time.time()
        time_since_last = current_time - _last_request_time
        if time_since_last < _MIN_REQUEST_INTERVAL:
            sleep_time = _MIN_REQUEST_INTERVAL - time_since_last
            time.sleep(sleep_time)
        _last_request_time = time.time()


def is_valid_accession(accession: str) -> bool:
    """Check if accession looks valid (basic format check)."""
    # Valid patterns: NC_######, NC_######.#, etc.
    pattern = r'^[A-Z]{1,2}_[0-9]{6,}(\.\d+)?$'
    return bool(re.match(pattern, accession))


def search_by_organism_name(organism: str, email: str) -> Optional[str]:
    """
    Search NCBI for chloroplast genome by organism name.
    Returns the best matching RefSeq accession or None.
    """
    Entrez.email = email
    
    # Try search with "chloroplast" keyword and complete genome filter
    search_term = f'"{organism}"[Organism] AND (chloroplast[Title] OR plastid[Title]) AND complete genome[Title] AND refseq[Filter]'
    
    try:
        _rate_limit()
        handle = Entrez.esearch(db="nucleotide", term=search_term, retmax=10)
        record = Entrez.read(handle)
        handle.close()
        
        if not record['IdList']:
            # Try broader search without "complete genome"
            search_term = f'"{organism}"[Organism] AND chloroplast[Title] AND refseq[Filter]'
            _rate_limit()
            handle = Entrez.esearch(db="nucleotide", term=search_term, retmax=10)
            record = Entrez.read(handle)
            handle.close()
            
            if not record['IdList']:
                return None
        
        # Check first few results for NC_ accession (RefSeq chloroplast)
        for uid in record['IdList'][:5]:
            _rate_limit()
            handle = Entrez.efetch(db="nucleotide", id=uid, rettype="acc", retmode="text")
            accession = handle.read().strip()
            handle.close()
            
            # Prefer NC_ accessions (RefSeq)
            if accession.startswith('NC_'):
                return accession
        
        # Fallback to first result if no NC_ found
        if record['IdList']:
            _rate_limit()
            handle = Entrez.efetch(db="nucleotide", id=record['IdList'][0], rettype="acc", retmode="text")
            accession = handle.read().strip()
            handle.close()
            return accession if accession else None
        
        return None
        
    except Exception as e:
        print(f"    Search error: {e}", file=sys.stderr)
        return None


def download_genbank_file(accession: str, output_path: Path, email: str, max_retries: int = 3) -> bool:
    """Download GenBank file with retry logic."""
    Entrez.email = email
    
    for attempt in range(max_retries):
        try:
            _rate_limit()
            
            with Entrez.efetch(
                db="nucleotide",
                id=accession,
                rettype="gbwithparts",
                retmode="text"
            ) as handle:
                content = handle.read()
            
            # Validate content
            if not content or len(content) < 100:
                raise ValueError("Downloaded content too small or empty")
            
            # Save to file
            output_path.write_text(content)
            return True
            
        except Exception as e:
            if attempt < max_retries - 1:
                wait_time = 1.0 * (2 ** attempt)  # Exponential backoff
                print(f"    Retry {attempt + 1}/{max_retries} after {wait_time}s: {e}", file=sys.stderr)
                time.sleep(wait_time)
            else:
                print(f"    Download failed after {max_retries} attempts: {e}", file=sys.stderr)
                return False
    
    return False


def compute_sha256(file_path: Path) -> str:
    """Compute SHA256 hash of file."""
    sha256_hash = hashlib.sha256()
    with open(file_path, "rb") as f:
        for byte_block in iter(lambda: f.read(4096), b""):
            sha256_hash.update(byte_block)
    return sha256_hash.hexdigest()


def process_genome(entry: GenomeEntry, output_dir: Path, email: str) -> DownloadResult:
    """Process a single genome entry with resolution and download."""
    
    timestamp = datetime.now().isoformat()
    print(f"[{entry.index}] {entry.organism} ({entry.accession})...", end=" ", flush=True)
    
    # Check if accession is valid
    if is_valid_accession(entry.accession):
        # Try direct download with valid-looking accession
        output_file = output_dir / "genomes" / f"{entry.accession}.gbk"
        output_file.parent.mkdir(parents=True, exist_ok=True)
        
        if output_file.exists():
            # Already cached
            file_size = output_file.stat().st_size
            sha256 = compute_sha256(output_file)
            print("✓ cached")
            
            return DownloadResult(
                index=entry.index,
                organism=entry.organism,
                original_accession=entry.accession,
                resolved_accession=entry.accession,
                status="success",
                source_method="accession",
                resolution_note="cached",
                timestamp=timestamp,
                file_path=str(output_file.relative_to(output_dir)),
                file_size_bytes=file_size,
                sha256=sha256,
                error_message=None
            )
        
        # Try downloading
        success = download_genbank_file(entry.accession, output_file, email)
        
        if success:
            file_size = output_file.stat().st_size
            sha256 = compute_sha256(output_file)
            print(f"✓ downloaded ({file_size:,} bytes)")
            
            return DownloadResult(
                index=entry.index,
                organism=entry.organism,
                original_accession=entry.accession,
                resolved_accession=entry.accession,
                status="success",
                source_method="accession",
                resolution_note="direct download",
                timestamp=timestamp,
                file_path=str(output_file.relative_to(output_dir)),
                file_size_bytes=file_size,
                sha256=sha256,
                error_message=None
            )
    
    # Accession invalid or download failed - try organism name search
    print(f"\n    Invalid/failed accession, searching by organism name...", end=" ", flush=True)
    
    resolved_accession = search_by_organism_name(entry.organism, email)
    
    if not resolved_accession:
        print("✗ unresolved")
        return DownloadResult(
            index=entry.index,
            organism=entry.organism,
            original_accession=entry.accession,
            resolved_accession=None,
            status="unresolved",
            source_method="unresolved",
            resolution_note="No matching chloroplast genome found in NCBI",
            timestamp=timestamp,
            file_path=None,
            file_size_bytes=None,
            sha256=None,
            error_message="Accession resolution failed"
        )
    
    print(f"resolved to {resolved_accession}")
    
    # Download resolved accession
    output_file = output_dir / "genomes" / f"{resolved_accession}.gbk"
    output_file.parent.mkdir(parents=True, exist_ok=True)
    
    success = download_genbank_file(resolved_accession, output_file, email)
    
    if success:
        file_size = output_file.stat().st_size
        sha256 = compute_sha256(output_file)
        print(f"    ✓ downloaded resolved ({file_size:,} bytes)")
        
        return DownloadResult(
            index=entry.index,
            organism=entry.organism,
            original_accession=entry.accession,
            resolved_accession=resolved_accession,
            status="success",
            source_method="name-search",
            resolution_note=f"Resolved from '{entry.accession}' to '{resolved_accession}' via organism name search",
            timestamp=timestamp,
            file_path=str(output_file.relative_to(output_dir)),
            file_size_bytes=file_size,
            sha256=sha256,
            error_message=None
        )
    else:
        print(f"    ✗ download failed")
        return DownloadResult(
            index=entry.index,
            organism=entry.organism,
            original_accession=entry.accession,
            resolved_accession=resolved_accession,
            status="failed",
            source_method="name-search",
            resolution_note=f"Resolved to '{resolved_accession}' but download failed",
            timestamp=timestamp,
            file_path=None,
            file_size_bytes=None,
            sha256=None,
            error_message="Download failed after resolution"
        )


def read_genome_list(file_path: Path) -> List[GenomeEntry]:
    """Read TSV genome list (index, organism, accession)."""
    entries = []
    with open(file_path) as f:
        for line_num, line in enumerate(f, 1):
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            
            parts = line.split("\t")
            if len(parts) < 3:
                print(f"WARNING: Skipping malformed line {line_num}: {line}", file=sys.stderr)
                continue
            
            entries.append(GenomeEntry(
                index=parts[0].strip(),
                organism=parts[1].strip(),
                accession=parts[2].strip()
            ))
    
    return entries


def generate_reports(results: List[DownloadResult], output_dir: Path):
    """Generate JSON and Markdown reports."""
    
    # JSON report
    json_report = {
        "timestamp": datetime.now().isoformat(),
        "total": len(results),
        "summary": {
            "success": sum(1 for r in results if r.status == "success"),
            "failed": sum(1 for r in results if r.status == "failed"),
            "unresolved": sum(1 for r in results if r.status == "unresolved")
        },
        "source_methods": {
            "accession": sum(1 for r in results if r.source_method == "accession"),
            "name-search": sum(1 for r in results if r.source_method == "name-search"),
            "unresolved": sum(1 for r in results if r.source_method == "unresolved")
        },
        "total_size_bytes": sum(r.file_size_bytes for r in results if r.file_size_bytes),
        "results": [asdict(r) for r in results]
    }
    
    json_path = output_dir / "download_report.json"
    with open(json_path, "w") as f:
        json.dump(json_report, f, indent=2)
    
    # Markdown report
    md_lines = ["# Genome Download Report", ""]
    md_lines.append(f"**Generated:** {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")
    md_lines.append(f"**Total Genomes:** {len(results)}")
    md_lines.append("")
    
    md_lines.append("## Summary")
    md_lines.append("")
    if len(results) > 0:
        success_pct = json_report['summary']['success']/len(results)*100
        md_lines.append(f"- **Success:** {json_report['summary']['success']} ({success_pct:.1f}%)")
    else:
        md_lines.append(f"- **Success:** 0")
    md_lines.append(f"- **Failed:** {json_report['summary']['failed']}")
    md_lines.append(f"- **Unresolved:** {json_report['summary']['unresolved']}")
    md_lines.append("")
    
    md_lines.append("## Source Methods")
    md_lines.append("")
    md_lines.append(f"- **Direct Accession:** {json_report['source_methods']['accession']}")
    md_lines.append(f"- **Organism Name Search:** {json_report['source_methods']['name-search']}")
    md_lines.append(f"- **Unresolved:** {json_report['source_methods']['unresolved']}")
    md_lines.append("")
    
    total_mb = json_report['total_size_bytes'] / (1024 * 1024)
    md_lines.append(f"**Total Downloaded:** {total_mb:.2f} MB")
    md_lines.append("")
    
    md_lines.append("## Details")
    md_lines.append("")
    md_lines.append("| Index | Organism | Original | Resolved | Status | Method | Note |")
    md_lines.append("|-------|----------|----------|----------|--------|--------|------|")
    
    for r in results:
        resolved = r.resolved_accession or "—"
        status_icon = "✓" if r.status == "success" else "✗"
        note = r.resolution_note[:50] + "..." if len(r.resolution_note) > 50 else r.resolution_note
        md_lines.append(f"| {r.index} | {r.organism} | {r.original_accession} | {resolved} | {status_icon} {r.status} | {r.source_method} | {note} |")
    
    md_path = output_dir / "download_report.md"
    md_path.write_text("\n".join(md_lines))
    
    print(f"\n📄 Reports generated:")
    print(f"  - {json_path}")
    print(f"  - {md_path}")


def main():
    parser = argparse.ArgumentParser(
        description="Download GenBank files with accession resolution and metadata tracking",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Example:
    python download_with_metadata.py genome_list_100.txt outputs/ --email your@email.com

Input file format (TSV):
    001	Arabidopsis thaliana	NC_000932
    002	Oryza sativa	NC_001320
    ...
"""
    )
    parser.add_argument("input_file", type=Path, help="TSV file with genome list (index, organism, accession)")
    parser.add_argument("output_dir", type=Path, help="Output directory for genomes and reports")
    parser.add_argument("--email", required=True, help="Email for NCBI (required by their policy)")
    
    args = parser.parse_args()
    
    # Validate inputs
    if not args.input_file.exists():
        print(f"ERROR: Input file not found: {args.input_file}", file=sys.stderr)
        sys.exit(1)
    
    # Create output directory
    args.output_dir.mkdir(parents=True, exist_ok=True)
    
    # Read genome list
    entries = read_genome_list(args.input_file)
    print(f"📋 Found {len(entries)} genome entries")
    print(f"📁 Output directory: {args.output_dir}")
    print(f"⏱️  Rate limit: {_MIN_REQUEST_INTERVAL}s between requests")
    print()
    
    # Process all genomes
    results = []
    for entry in entries:
        result = process_genome(entry, args.output_dir, args.email)
        results.append(result)
    
    # Generate reports
    print()
    print("=" * 80)
    generate_reports(results, args.output_dir)
    
    # Final summary
    success = sum(1 for r in results if r.status == "success")
    failed = sum(1 for r in results if r.status == "failed")
    unresolved = sum(1 for r in results if r.status == "unresolved")
    
    print()
    print(f"✅ Success: {success}/{len(results)}")
    if failed > 0:
        print(f"❌ Failed: {failed}")
    if unresolved > 0:
        print(f"❓ Unresolved: {unresolved}")
    
    if failed > 0 or unresolved > 0:
        sys.exit(1)


if __name__ == "__main__":
    main()
