"""
Robust GenBank downloader with NCBI verification and fallback.
"""

import logging
import hashlib
import time
import threading
import random
from pathlib import Path
from typing import Optional, Dict
from Bio import Entrez
from urllib.error import HTTPError

# Initialize Entrez (email should be set by user/config ideally, using generic for now)
Entrez.email = "ffurkandemir0@gmail.com"
Entrez.tool = "cpvis"

logger = logging.getLogger("cpvis.downloader")

# Rate limiting: NCBI allows max 3 requests/second without API key
# Using 0.5 seconds between requests for safety with parallel jobs
_last_request_time = 0
_MIN_REQUEST_INTERVAL = 0.5
_rate_limit_lock = threading.Lock()

# Retry configuration
_MAX_RETRIES = 3
_BASE_BACKOFF = 1.0  # seconds
_MAX_BACKOFF = 16.0  # seconds

def _rate_limit():
    """Enforce rate limiting for NCBI requests (thread-safe)."""
    global _last_request_time
    with _rate_limit_lock:
        current_time = time.time()
        time_since_last = current_time - _last_request_time
        if time_since_last < _MIN_REQUEST_INTERVAL:
            sleep_time = _MIN_REQUEST_INTERVAL - time_since_last
            time.sleep(sleep_time)
        _last_request_time = time.time()

def _exponential_backoff_with_jitter(attempt: int) -> float:
    """Calculate exponential backoff delay with jitter."""
    base_delay = min(_BASE_BACKOFF * (2 ** attempt), _MAX_BACKOFF)
    jitter = random.uniform(0, base_delay * 0.1)  # 10% jitter
    return base_delay + jitter

def search_ncbi(query: str, retmax: int = 5) -> Optional[str]:
    """Search NCBI Nucleotide and return the first accession."""
    for attempt in range(_MAX_RETRIES):
        _rate_limit()
        try:
            handle = Entrez.esearch(db="nucleotide", term=query, retmax=retmax)
            record = Entrez.read(handle)
            handle.close()
            if record["IdList"]:
                # Fetch summary to get accession (IdList has GIs or Accessions)
                ids = record["IdList"]
                _rate_limit()
                handle = Entrez.esummary(db="nucleotide", id=",".join(ids))
                summaries = Entrez.read(handle)
                handle.close()
                if summaries:
                    return summaries[0]["Caption"]  # Accession
            return None
        except HTTPError as e:
            if e.code == 429 and attempt < _MAX_RETRIES - 1:
                delay = _exponential_backoff_with_jitter(attempt)
                logger.warning(f"Rate limited on NCBI search, retrying in {delay:.2f}s (attempt {attempt+1}/{_MAX_RETRIES})")
                time.sleep(delay)
                continue
            else:
                logger.warning(f"NCBI Search failed for query '{query}': {e}")
                return None
        except Exception as e:
            logger.warning(f"NCBI Search failed for query '{query}': {e}")
            return None
    return None

def fetch_genome(
    accession: str,
    output_dir: Path,
    organism_hint: Optional[str] = None,
    force: bool = False
) -> Dict:
    """
    Download genome file, handling dirty inputs and validation.
    
    Args:
        accession: Accession string (e.g. NC_000932) or organism name if fuzzy
        output_dir: Directory to save .gbk file
        organism_hint: Optional organism name to aid search if accession fails
        force: Force download even if exists
        
    Returns:
        Dict with keys: success, method, resolved_acc, path, note, origin
    """
    output_dir.mkdir(parents=True, exist_ok=True)
    
    # Input cleanup
    input_acc = accession.strip()
    # Basic cleanup of version numbers for file naming consistency if desired? 
    # Actually, keep version if provided, but cleaning generic garbage.
    
    # Check "dirty" markers
    needs_search = False
    if "*" in input_acc or "xx" in input_acc.lower() or " " in input_acc:
        needs_search = True

    resolved_acc = input_acc
    method = "direct"
    note = "ok"

    # Helper for search
    def perform_search_fallback():
        query_parts = []
        if organism_hint:
             query_parts.append(f"{organism_hint}[Organism]")
        elif " " in input_acc: # Treat input as organism name if it has spaces
             query_parts.append(f"{input_acc}[Organism]")
        
        query_parts.append("chloroplast[Title]")
        query_parts.append("complete genome[Title]")
        
        query = " AND ".join(query_parts)
        if not query_parts: return None
        
        logger.info(f"Searching NCBI: {query}")
        return search_ncbi(query)

    # 1. Resolve Accession if needed
    if needs_search:
        found = perform_search_fallback()
        if found:
            resolved_acc = found
            method = "search"
            note = f"Resolved '{input_acc}' to {resolved_acc}"
        else:
            return {
                "success": False, 
                "method": "failed", 
                "note": "Could not resolve input to an accession",
                "resolved_acc": None,
                "origin": None
            }
            
    # 2. Check Cache
    final_file = output_dir / f"{resolved_acc}.gbk"
    if final_file.exists() and not force:
        return {
            "success": True, 
            "method": "cache", 
            "note": "From cache",
            "resolved_acc": resolved_acc, 
            "path": str(final_file),
            "origin": "cache"
        }
        
    # 3. Download with retries
    last_error = None
    for attempt in range(_MAX_RETRIES):
        try:
            logger.info(f"Downloading {resolved_acc}... (attempt {attempt+1}/{_MAX_RETRIES})")
            _rate_limit()  # Rate limiting before NCBI request
            handle = Entrez.efetch(db="nucleotide", id=resolved_acc, rettype="gbwithparts", retmode="text")
            data = handle.read()
            handle.close()
            
            # Validation
            if not data or "LOCUS" not in data:
                # Fallback for Direct fail (e.g. 404/400 bad coords)
                 if method == "direct" and attempt == 0:
                     logger.warning(f"Direct fetch failed for {resolved_acc}. Trying search fallback...")
                     found = perform_search_fallback()
                     if found and found != resolved_acc:
                         resolved_acc = found
                         method = "fallback_search"
                         note = f"Fallback search found new acc {resolved_acc}"
                         # Retry download with new accession
                         _rate_limit()  # Rate limiting before retry
                         handle = Entrez.efetch(db="nucleotide", id=resolved_acc, rettype="gbwithparts", retmode="text")
                         data = handle.read()
                         handle.close()
                     else:
                         raise ValueError("Empty or invalid data received")
                 else:
                     raise ValueError("Empty or invalid data received")

            # Save
            final_file = output_dir / f"{resolved_acc}.gbk"
            final_file.write_text(data)
            
            return {
                "success": True, 
                "method": method, 
                "note": note,
                "resolved_acc": resolved_acc, 
                "path": str(final_file),
                "origin": "download"
            }

        except HTTPError as e:
            last_error = e
            if e.code == 429 and attempt < _MAX_RETRIES - 1:
                # Rate limited - exponential backoff with jitter
                delay = _exponential_backoff_with_jitter(attempt)
                logger.warning(f"HTTP 429 (rate limited) for {resolved_acc}, retrying in {delay:.2f}s (attempt {attempt+1}/{_MAX_RETRIES})")
                time.sleep(delay)
                continue
            else:
                # Final attempt or non-429 error
                logger.error(f"HTTP error {e.code} for {resolved_acc}: {e}")
                return {
                    "success": False, 
                    "method": method, 
                    "note": f"HTTP Error {e.code}: {e.msg}",
                    "resolved_acc": resolved_acc,
                    "origin": None
                }
        except Exception as e:
            last_error = e
            if attempt < _MAX_RETRIES - 1:
                # Retry on generic errors
                delay = _exponential_backoff_with_jitter(attempt)
                logger.warning(f"Error downloading {resolved_acc}: {e}, retrying in {delay:.2f}s")
                time.sleep(delay)
                continue
            else:
                logger.error(f"Download error for {resolved_acc}: {e}")
                return {
                    "success": False, 
                    "method": method, 
                    "note": str(e),
                    "resolved_acc": resolved_acc,
                    "origin": None
                }
    
    # All retries exhausted
    return {
        "success": False, 
        "method": method, 
        "note": f"Failed after {_MAX_RETRIES} retries: {last_error}",
        "resolved_acc": resolved_acc,
        "origin": None
    }
