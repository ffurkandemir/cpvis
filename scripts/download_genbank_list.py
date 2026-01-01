#!/usr/bin/env python3
"""
Download GenBank files from a list of accession numbers with rate limiting.

Usage:
    python download_genbank_list.py accessions.txt output_dir/

Features:
- Thread-safe rate limiting (0.5s between requests)
- Automatic retry on failures
- Cache checking to skip already downloaded files
- Progress reporting
"""

import argparse
import sys
import time
import threading
from pathlib import Path
from typing import List, Tuple

try:
    from Bio import Entrez
except ImportError:
    print("ERROR: BioPython not installed. Install with: pip install biopython", file=sys.stderr)
    sys.exit(1)


# Rate limiting globals
_rate_limit_lock = threading.Lock()
_last_request_time = 0.0
_MIN_REQUEST_INTERVAL = 0.5  # seconds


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


def download_genbank(accession: str, output_dir: Path, email: str = "your_email@example.com") -> Tuple[bool, str]:
    """
    Download a single GenBank file with rate limiting.
    
    Args:
        accession: GenBank accession number
        output_dir: Directory to save the file
        email: Email for NCBI (required by their policy)
    
    Returns:
        Tuple of (success, message)
    """
    Entrez.email = email
    output_file = output_dir / f"{accession}.gbk"
    
    # Check if already downloaded
    if output_file.exists():
        return True, "cached"
    
    # Download with rate limiting and retry
    max_retries = 3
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
            
            # Save to file
            output_file.write_text(content)
            return True, f"downloaded (attempt {attempt + 1})"
            
        except Exception as e:
            error_msg = str(e)
            if attempt < max_retries - 1:
                # Wait longer before retry
                time.sleep(1.0 * (attempt + 1))
                continue
            else:
                return False, f"failed: {error_msg}"


def read_accession_list(file_path: Path) -> List[str]:
    """Read accession numbers from file (one per line)."""
    accessions = []
    with open(file_path) as f:
        for line in f:
            line = line.strip()
            if line and not line.startswith("#"):
                accessions.append(line)
    return accessions


def main():
    parser = argparse.ArgumentParser(
        description="Download GenBank files from a list of accession numbers",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Example:
    python download_genbank_list.py accessions.txt downloaded/ --email your@email.com
    
The accessions.txt file should contain one accession per line:
    NC_000932
    NC_001666
    NC_002202
    ...
"""
    )
    parser.add_argument("accessions_file", type=Path, help="File with accession numbers (one per line)")
    parser.add_argument("output_dir", type=Path, help="Directory to save downloaded files")
    parser.add_argument("--email", default="your_email@example.com", 
                       help="Email for NCBI (required by their policy)")
    parser.add_argument("--jobs", type=int, default=1,
                       help="Number of parallel downloads (use 1 for safest rate limiting)")
    
    args = parser.parse_args()
    
    # Validate inputs
    if not args.accessions_file.exists():
        print(f"ERROR: Accessions file not found: {args.accessions_file}", file=sys.stderr)
        sys.exit(1)
    
    # Create output directory
    args.output_dir.mkdir(parents=True, exist_ok=True)
    
    # Read accessions
    accessions = read_accession_list(args.accessions_file)
    print(f"Found {len(accessions)} accessions to download")
    print(f"Output directory: {args.output_dir}")
    print(f"Rate limit: {_MIN_REQUEST_INTERVAL}s between requests")
    print()
    
    if args.jobs > 1:
        print(f"WARNING: Using {args.jobs} parallel jobs. This may cause rate limit issues.", file=sys.stderr)
        print("         Consider using --jobs 1 for safest operation.", file=sys.stderr)
        print()
    
    # Download sequentially (safest for rate limiting)
    success_count = 0
    cached_count = 0
    failed = []
    
    for i, accession in enumerate(accessions, 1):
        print(f"[{i}/{len(accessions)}] {accession}...", end=" ", flush=True)
        
        success, message = download_genbank(accession, args.output_dir, args.email)
        
        if success:
            success_count += 1
            if message == "cached":
                cached_count += 1
            print(f"✓ {message}")
        else:
            failed.append((accession, message))
            print(f"✗ {message}")
    
    # Summary
    print()
    print("=" * 60)
    print(f"SUMMARY:")
    print(f"  Total: {len(accessions)}")
    print(f"  Downloaded: {success_count - cached_count}")
    print(f"  Cached: {cached_count}")
    print(f"  Failed: {len(failed)}")
    
    if failed:
        print()
        print("Failed accessions:")
        for acc, msg in failed:
            print(f"  - {acc}: {msg}")
        sys.exit(1)
    else:
        print()
        print("✓ All downloads completed successfully!")


if __name__ == "__main__":
    main()
