"""
Batch processing engine for cpvis.
Handles parallel execution, input collection, and consolidated reporting.
"""

import sys
import time
import json
import logging
import concurrent.futures
from pathlib import Path
from typing import List, Dict, Optional, Any
from dataclasses import dataclass, field, asdict
from datetime import datetime

from . import __version__

logger = logging.getLogger("cpvis.batch")

@dataclass
class BatchResult:
    input_source: str
    accession: Optional[str] = None
    organism: Optional[str] = None
    status: str = "pending"  # success, skipped, error, failed
    time_taken: float = 0.0
    output_files: Dict[str, str] = field(default_factory=dict)
    error_msg: Optional[str] = None
    notes: str = ""
    input_origin: Optional[str] = None  # "local", "cache", "download"
    ir_length: Optional[int] = None
    detection_method: Optional[str] = None
    confidence: Optional[str] = None
    genome_length: Optional[int] = None
    
    def to_dict(self):
        return asdict(self)

class BatchProcessor:
    def __init__(
        self, 
        output_dir: Path, 
        jobs: int = 1, 
        force: bool = False, 
        timeout: int = 15, 
        ir_mode: str = "auto",
        per_genome_dir: bool = False,
        cache_dir: Optional[Path] = None,
        no_download: bool = False,
        min_genome_length: int = 10000,
        max_genome_length: int = 2000000,
        skip_on_preflight_fail: bool = True,
        salvage_on_invariant: bool = False,
    ):
        self.output_dir = Path(output_dir)
        self.jobs = jobs
        self.force = force
        self.timeout = timeout
        self.ir_mode = ir_mode
        self.per_genome_dir = per_genome_dir
        self.no_download = no_download
        self.min_genome_length = min_genome_length
        self.max_genome_length = max_genome_length
        self.skip_on_preflight_fail = skip_on_preflight_fail
        self.salvage_on_invariant = salvage_on_invariant
        self.inputs = []  # List of (type, value) tuples. type: 'file' or 'accession'
        
        # Directories
        self.svg_dir = self.output_dir / "svgs"
        self.report_dir = self.output_dir / "reports"
        self.cache_dir = cache_dir if cache_dir else (self.output_dir / "cache")
        
        for d in [self.svg_dir, self.report_dir, self.cache_dir]:
            d.mkdir(parents=True, exist_ok=True)

    def add_from_directory(self, folder: Path, recursive: bool = False, patterns: List[str] = None):
        """Scan directory for GenBank files."""
        folder = Path(folder)
        if not folder.exists():
            logger.error(f"Directory not found: {folder}")
            return
        
        if patterns is None:
            patterns = ["*.gb", "*.gbk", "*.genbank"]
            
        glob_func = folder.rglob if recursive else folder.glob
        files = []
        for pattern in patterns:
            files.extend(glob_func(pattern))
        
        # Deterministic sort for reproducibility
        files = sorted(set(files), key=lambda p: str(p))
        
        logger.info(f"Found {len(files)} files in {folder}")
        for f in files:
            self.inputs.append(('file', f))

    def add_from_list(self, list_file: Path):
        """Read accession list from text file."""
        if not list_file.exists():
            logger.error(f"List file not found: {list_file}")
            return
            
        count = 0
        with open(list_file) as f:
            for line in f:
                line = line.strip()
                if not line or line.startswith("#"):
                    continue
                self.inputs.append(('accession', line))
                count += 1
        logger.info(f"Added {count} accessions from list")

    def run(self, report_json: bool = False):
        """Execute processing pool."""
        results = []
        
        if not self.inputs:
            logger.warning("No inputs to process")
            return results
        
        logger.info(f"Starting batch processing of {len(self.inputs)} items with {self.jobs} jobs")
        
        with concurrent.futures.ProcessPoolExecutor(max_workers=self.jobs) as executor:
            # Map input to futures
            future_map = {}
            for inp_type, inp_val in self.inputs:
                fut = executor.submit(
                    _worker_task, 
                    inp_type, 
                    inp_val, 
                    self.output_dir, 
                    self.cache_dir,
                    self.ir_mode,
                    self.timeout,
                    self.force,
                    self.per_genome_dir,
                    self.no_download,
                    self.min_genome_length,
                    self.max_genome_length,
                    self.skip_on_preflight_fail,
                    self.salvage_on_invariant,
                )
                future_map[fut] = (inp_type, inp_val)
                
            # Collect results
            completed_count = 0
            for future in concurrent.futures.as_completed(future_map):
                inp_type, inp_val = future_map[future]
                try:
                    res = future.result()
                    results.append(res)
                except Exception as e:
                    logger.error(f"Critical worker failure for {inp_val}: {e}")
                    # Ensure accession is populated from input_source
                    acc = str(inp_val) if inp_type == 'accession' else Path(inp_val).stem
                    results.append(BatchResult(
                        input_source=str(inp_val),
                        accession=acc,
                        status="failed", 
                        error_msg=str(e),
                        notes="fail:worker_crash"
                    ))
                
                completed_count += 1
                if completed_count % 5 == 0 or completed_count == len(self.inputs):
                    print(f"Progress: {completed_count}/{len(self.inputs)}", file=sys.stderr)

        # Generate reports
        self._generate_batch_report(results, report_json=report_json)
        return results

    def _generate_batch_report(self, results: List[BatchResult], report_json: bool = False):
        """Generate consolidated Markdown and optional JSON reports."""
        # Sort results for deterministic output
        results.sort(key=lambda x: str(x.input_source))
        
        total = len(results)
        success = sum(1 for r in results if r.status == "success")
        skipped = sum(1 for r in results if r.status == "skipped")
        error = sum(1 for r in results if r.status == "error")
        failed = sum(1 for r in results if r.status == "failed")
        # Resolved = inputs that were successfully resolved to a genome record (even if later failed processing)
        # Exclude: unresolved, download_error, input_missing
        resolved = sum(1 for r in results if r.status not in ("unresolved", "download_error", "input_missing"))
        # Downloaded: inputs successfully downloaded and cached (based on input_origin field)
        # Only count successful downloads and cache hits (not local files or failures)
        downloaded = sum(1 for r in results if r.input_origin in ("download", "cache"))
        
        # Helper: format size
        def _format_size_bp(bp: Optional[int]) -> str:
            """Format genome size in human-readable form."""
            if bp is None:
                return "-"
            if bp < 10_000:
                return f"{bp:,} bp"
            elif bp < 1_000_000:
                return f"{bp/1000:.1f} kb"
            else:
                return f"{bp/1_000_000:.2f} Mb"
        
        # Invariant checks
        assert len(results) == total, "summary.total must equal len(results)"
        if self.inputs:  # Only check if inputs were collected
            assert len(results) == len(self.inputs), "One result per input required"
        # Verify status taxonomy
        allowed_statuses = {"success", "skipped", "error", "failed", "unresolved", "download_error", "input_missing", "parse_error", "timeout"}
        for r in results:
            assert r.status in allowed_statuses, f"Invalid status: {r.status}"
        
        # Markdown Report
        report_md_path = self.report_dir / "batch_report.md"
        
        with open(report_md_path, "w") as f:
            f.write(f"# cpvis Batch Report\n\n")
            f.write(f"**Date**: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}  \n")
            f.write(f"**cpvis version**: {__version__}  \n")
            f.write(f"**Total genomes**: {total}  \n")
            f.write(f"**Successful**: {success}  \n")
            f.write(f"**Skipped**: {skipped}  \n")
            f.write(f"**Error**: {error}  \n")
            f.write(f"**Failed**: {failed}  \n")
            f.write(f"**Resolved**: {resolved}  \n")
            f.write(f"**Downloaded/Cached**: {downloaded}  \n\n")
            
            # Configuration block
            f.write("## Configuration\n\n")
            f.write(f"- **Jobs**: {self.jobs}  \n")
            f.write(f"- **Timeout**: {self.timeout}s  \n")
            f.write(f"- **Min Genome Length**: {_format_size_bp(self.min_genome_length)}  \n")
            f.write(f"- **Max Genome Length**: {_format_size_bp(self.max_genome_length)}  \n")
            f.write(f"- **Skip on Preflight Fail**: {self.skip_on_preflight_fail}  \n")
            f.write(f"- **Salvage on Invariant**: {self.salvage_on_invariant}  \n\n")
            
            f.write("## Summary Table\n\n")
            f.write("| Input | Accession | Status | IR Length | Method | Confidence | Time (s) | Notes |\n")
            f.write("|-------|-----------|--------|-----------|--------|------------|----------|-------|\n")
            
            for r in results:
                input_name = Path(r.input_source).name if r.input_source else "-"
                acc = r.accession if r.accession else "-"
                ir_len = _format_size_bp(r.ir_length) if r.ir_length else "-"
                method = r.detection_method if r.detection_method else "-"
                conf = r.confidence if r.confidence else "-"
                # Ensure notes is never empty
                notes = r.notes if r.notes else "ok"
                
                f.write(f"| {input_name} | {acc} | {r.status} | {ir_len} | {method} | {conf} | {r.time_taken:.2f} | {notes} |\n")
            
            # Slowest Processing section
            successful = [r for r in results if r.status == "success"]
            if successful and len(successful) >= 5:
                slowest = sorted(successful, key=lambda x: x.time_taken, reverse=True)[:5]
                
                f.write("\n## Slowest Processing (Top 5)\n\n")
                f.write("| Input | Time | Genome Size | Method | Confidence | Notes |\n")
                f.write("|-------|------|-------------|--------|------------|-------|\n")
                
                for r in slowest:
                    input_name = Path(r.input_source).name if r.input_source else r.accession or "-"
                    size_fmt = _format_size_bp(r.genome_length)
                    notes = r.notes if r.notes else "ok"
                    f.write(
                        f"| {input_name} | {r.time_taken:.2f}s | {size_fmt} | "
                        f"{r.detection_method or '-'} | {r.confidence or '-'} | {notes} |\n"
                    )
            
            # Skipped Summary section
            skipped_results = [r for r in results if r.status == "skipped"]
            if skipped_results:
                f.write("\n## Skipped Summary\n\n")
                # Group by reason code
                skip_reasons = {}
                for r in skipped_results:
                    # Extract reason code from notes (format: skip:reason_code:details)
                    if r.notes and r.notes.startswith("skip:"):
                        parts = r.notes.split(":", 2)
                        if len(parts) >= 2:
                            reason = parts[1]
                            skip_reasons[reason] = skip_reasons.get(reason, 0) + 1
                        else:
                            skip_reasons["unknown"] = skip_reasons.get("unknown", 0) + 1
                    else:
                        skip_reasons["unknown"] = skip_reasons.get("unknown", 0) + 1
                
                f.write("| Reason | Count |\n")
                f.write("|--------|-------|\n")
                for reason, count in sorted(skip_reasons.items()):
                    f.write(f"| {reason} | {count} |\n")
                f.write("\n")
            
            # Failed section (includes unresolved, download_error, input_missing, parse_error, timeout, failed)
            failed_results = [r for r in results if r.status in ("failed", "unresolved", "download_error", "input_missing", "parse_error", "timeout")]
            if failed_results:
                f.write("\n## Failed/Unresolved\n\n")
                for r in failed_results:
                    f.write(f"- **{Path(r.input_source).name}** ({r.status}): {r.error_msg or r.notes}\n")
            
            # Detailed per-genome section
            f.write("\n## Detailed Results\n\n")
            for r in results:
                f.write(f"### {Path(r.input_source).name}\n\n")
                f.write(f"- **Accession**: {r.accession or 'N/A'}\n")
                f.write(f"- **Organism**: {r.organism or 'N/A'}\n")
                f.write(f"- **Status**: {r.status}\n")
                f.write(f"- **Time**: {r.time_taken:.2f}s\n")
                if r.detection_method:
                    f.write(f"- **IR Detection Method**: {r.detection_method}\n")
                if r.confidence:
                    f.write(f"- **IR Confidence**: {r.confidence}\n")
                if r.ir_length:
                    f.write(f"- **IR Length**: {r.ir_length} bp\n")
                if r.notes:
                    f.write(f"- **Notes**: {r.notes}\n")
                if r.error_msg:
                    f.write(f"- **Error**: {r.error_msg}\n")
                if r.output_files:
                    f.write("- **Output Files**:\n")
                    for key, path in r.output_files.items():
                        f.write(f"  - {key}: {path}\n")
                f.write("\n")

        logger.info(f"Batch report generated: {report_md_path}")
        
        # JSON Report (optional)
        if report_json:
            report_json_path = self.report_dir / "batch_report.json"
            json_data = {
                "date": datetime.now().isoformat(),
                "cpvis_version": __version__,
                "summary": {
                    "total": total,
                    "success": success,
                    "skipped": skipped,
                    "error": error,
                    "failed": failed,
                    "resolved": resolved,
                    "downloaded": downloaded,
                },
                "configuration": {
                    "jobs": self.jobs,
                    "timeout": self.timeout,
                    "min_genome_length": self.min_genome_length,
                    "max_genome_length": self.max_genome_length,
                    "skip_on_preflight_fail": self.skip_on_preflight_fail,
                    "salvage_on_invariant": self.salvage_on_invariant,
                },
                "results": [r.to_dict() for r in results]
            }
            with open(report_json_path, "w") as f:
                json.dump(json_data, f, indent=2)
            logger.info(f"JSON report generated: {report_json_path}")

# =============================================================================
# UTILITY FUNCTIONS
# =============================================================================

def _format_size_bp(bp: Optional[int]) -> str:
    """Format genome size in human-readable form."""
    if bp is None:
        return "-"
    if bp < 10_000:
        return f"{bp:,} bp"
    elif bp < 1_000_000:
        return f"{bp/1000:.1f} kb"
    else:
        return f"{bp/1_000_000:.2f} Mb"


def _add_note(existing: str, new_note: str) -> str:
    """Helper to append notes."""
    if not existing:
        return new_note
    if new_note in existing:
        return existing
    return f"{existing}; {new_note}"


def _fast_locus_length(gbk_path: Path) -> Optional[int]:
    """
    Fast genome length extraction from LOCUS line without BioPython.
    
    Reads first 8KB of file to find LOCUS line and extract length.
    Format: LOCUS <name> <length> bp|aa ...
    
    Returns:
        Genome length in bp, or None if parsing fails
    """
    try:
        with open(gbk_path, 'rb') as f:
            # Read first 8KB (enough for LOCUS line)
            header = f.read(8192).decode('utf-8', errors='ignore')
            
            for line in header.split('\n'):
                if line.startswith('LOCUS'):
                    parts = line.split()
                    # Look for number followed by 'bp' or 'aa'
                    for i, part in enumerate(parts):
                        if part.isdigit() and i + 1 < len(parts):
                            if parts[i + 1] in ('bp', 'aa'):
                                return int(part)
        return None
    except Exception:
        return None


def _preflight_check(file_path: Path, min_len: int, max_len: int) -> tuple[bool, str, Optional[int]]:
    """
    Real fail-fast preflight validation WITHOUT BioPython parsing.
    
    Checks:
    1. File size (optional: skip if >200MB)
    2. LOCUS line parsing for genome length
    3. min/max threshold validation
    
    Returns:
        (passed, reason_code, genome_length)
        - passed: True if should proceed to parsing
        - reason_code: machine-readable reason (for skip notes)
        - genome_length: extracted length or None
    """
    # Optional: File size check (skip extremely large files)
    try:
        file_size_bytes = file_path.stat().st_size
        # If file is >200MB, likely not a plastome
        if file_size_bytes > 200 * 1024 * 1024:
            return False, f"file_too_large_bytes:{file_size_bytes}>209715200", None
    except Exception:
        pass
    
    # Extract length from LOCUS line
    length = _fast_locus_length(file_path)
    
    if length is None:
        # Cannot parse LOCUS line
        return False, "locus_parse_failed", None
    
    # Check thresholds
    if length < min_len:
        return False, f"genome_too_small:{length}<{min_len}", length
    
    if length > max_len:
        return False, f"genome_too_large:{length}>{max_len}", length
    
    return True, "ok", length


def _attempt_salvage(genome, original_method: str) -> tuple[Optional[Any], bool]:
    """
    Attempt IR detection with alternative methods after invariant failure.
    Only for annotation failures.
    
    Returns: (salvaged_report, success)
    """
    from .plastome import generate_boundary_report, IRMode, RegionStatus, circular_length
    
    # Only salvage annotation failures
    if original_method != 'annotation':
        return None, False
    
    # Try alternative methods in order
    for mode in [IRMode.DETECT, IRMode.AUTO]:
        try:
            report = generate_boundary_report(genome, ir_mode=mode)
            
            if report.status in (RegionStatus.ANNOTATED, RegionStatus.DETECTED):
                # Validate with invariants
                if report.ira_start is not None and report.irb_start is not None:
                    ira_len = circular_length(report.ira_start, report.ira_end, genome.length)
                    irb_len = circular_length(report.irb_start, report.irb_end, genome.length)
                    
                    if ira_len == irb_len:
                        return report, True
        except Exception:
            continue
    
    return None, False


# =============================================================================
# WORKER FUNCTION (Top level for pickling)
# =============================================================================

def _worker_task(
    inp_type, 
    inp_val, 
    output_dir, 
    cache_dir,
    ir_mode, 
    timeout, 
    force, 
    per_genome_dir,
    no_download,
    min_genome_length,
    max_genome_length,
    skip_on_preflight_fail,
    salvage_on_invariant,
) -> BatchResult:
    """Independent worker process logic."""
    import signal
    import time
    from pathlib import Path
    from .io.genbank import parse_genbank
    from .io.downloader import fetch_genome
    from .plastome import generate_boundary_report, IRMode
    from .render_svg import render_svg
    from .layout import CircularLayout
    
    t0 = time.time()
    res = BatchResult(input_source=str(inp_val))
    
    # Timeout handler
    def timeout_handler(signum, frame):
        raise TimeoutError(f"Processing exceeded {timeout}s timeout")
    
    try:
        # Set timeout alarm
        signal.signal(signal.SIGALRM, timeout_handler)
        signal.alarm(timeout)
        
        # 1. Acquire File
        gbk_path = None
        download_note = ""
        
        if inp_type == 'file':
            gbk_path = Path(inp_val)
            res.accession = gbk_path.stem  # Temporary
            res.input_origin = "local"
            
            # PREFLIGHT CHECK for file inputs
            passed, reason, genome_length = _preflight_check(
                gbk_path, min_genome_length, max_genome_length
            )
            
            if not passed:
                if skip_on_preflight_fail:
                    res.status = "skipped"
                    res.notes = f"skip:{reason}"
                    res.genome_length = genome_length
                    signal.alarm(0)
                    res.time_taken = time.time() - t0
                    return res
                else:
                    # Continue with warning
                    res.notes = _add_note(res.notes, f"warn:{reason}")
                    res.genome_length = genome_length
            else:
                res.genome_length = genome_length
        elif inp_type == 'accession':
            if no_download:
                # Check cache only
                potential_file = cache_dir / f"{inp_val}.gbk"
                if potential_file.exists():
                    gbk_path = potential_file
                    res.accession = inp_val
                    res.input_origin = "cache"
                else:
                    res.accession = inp_val  # Ensure accession is populated
                    res.status = "failed"
                    res.error_msg = "Not in cache and --no-download set"
                    res.notes = "fail:not_in_cache"
                    signal.alarm(0)  # Cancel alarm
                    res.time_taken = time.time() - t0
                    return res
            else:
                # Download/resolve
                dl_res = fetch_genome(str(inp_val), cache_dir, force=force)
                if not dl_res['success']:
                    # Map to failed status with appropriate notes
                    res.accession = str(inp_val)  # Ensure accession is populated
                    res.status = "failed"
                    res.error_msg = dl_res['note']
                    
                    # Classify failure type
                    error_msg_lower = dl_res['note'].lower()
                    if "429" in dl_res['note'] or "too many requests" in error_msg_lower or "rate limit" in error_msg_lower:
                        res.notes = "fail:rate_limited"
                    elif "not found" in error_msg_lower or "404" in dl_res['note'] or "invalid" in error_msg_lower:
                        res.notes = "fail:accession_unresolved"
                    elif "download" in error_msg_lower or "fetch" in error_msg_lower:
                        res.notes = "fail:download_failed"
                    else:
                        res.notes = "fail:accession_unresolved"
                    
                    signal.alarm(0)
                    res.time_taken = time.time() - t0
                    return res
                gbk_path = Path(dl_res['path'])
                res.accession = dl_res.get('resolved_acc', inp_val)
                
                # Set input_origin from download result
                res.input_origin = dl_res.get('origin', 'download')
        
        if not gbk_path or not gbk_path.exists():
            # Ensure accession is populated
            if not res.accession:
                res.accession = Path(inp_val).stem if inp_type == 'file' else str(inp_val)
            res.status = "failed"
            res.error_msg = "File path invalid"
            res.notes = "fail:file_not_found"
            signal.alarm(0)
            res.time_taken = time.time() - t0
            return res
        
        # 2. Parse
        try:
            genome = parse_genbank(gbk_path)
            res.organism = genome.name
            if not res.accession:
                res.accession = genome.name
            
            # Store genome length
            if not res.genome_length:
                res.genome_length = genome.length
            
            # Large genome warning (80% of max threshold)
            if genome.length > max_genome_length * 0.8:
                res.notes = _add_note(res.notes, "warn:large_genome")
                
        except Exception as e:
            res.status = "failed"
            res.error_msg = str(e)
            res.notes = "fail:parse_error"
            signal.alarm(0)
            res.time_taken = time.time() - t0
            return res
        
        # 3. Analyze (IR boundaries)
        ir_enum = IRMode.AUTO
        if ir_mode.lower() == 'detect':
            ir_enum = IRMode.DETECT
        elif ir_mode.lower() == 'annotation':
            ir_enum = IRMode.ANNOTATION
        elif ir_mode.lower() == 'off':
            ir_enum = IRMode.OFF
        
        report = generate_boundary_report(genome, ir_mode=ir_enum)
        
        # Determine output location
        if per_genome_dir:
            genome_output_dir = output_dir / "genomes" / gbk_path.stem
            genome_output_dir.mkdir(parents=True, exist_ok=True)
            svg_file = genome_output_dir / f"{gbk_path.stem}.svg"
            rpt_file = genome_output_dir / f"{gbk_path.stem}_report.tsv"
        else:
            svg_dir = output_dir / "svgs"
            rpt_dir = output_dir / "reports"
            svg_dir.mkdir(parents=True, exist_ok=True)
            rpt_dir.mkdir(parents=True, exist_ok=True)
            svg_file = svg_dir / f"{gbk_path.stem}.svg"
            rpt_file = rpt_dir / f"{gbk_path.stem}_report.tsv"
        
        # Save per-genome report
        rpt_file.write_text(report.to_tsv())
        
        # Extract IR info - ONLY from final coordinates, not intermediate values
        res.detection_method = report.detection_method
        res.confidence = report.confidence.value if report.confidence else None
        
        # Calculate IR length ONLY if status allows it (source of truth: final coordinates)
        from .plastome import RegionStatus, circular_length
        
        if report.status in (RegionStatus.ANNOTATED, RegionStatus.DETECTED):
            # Validate invariants
            invariant_errors = []
            
            # Check coordinates exist
            if report.ira_start is None or report.ira_end is None:
                invariant_errors.append("ira_coords_missing")
            if report.irb_start is None or report.irb_end is None:
                invariant_errors.append("irb_coords_missing")
            
            if not invariant_errors:
                # Calculate lengths using circular_length function
                ira_len = circular_length(report.ira_start, report.ira_end, genome.length)
                irb_len = circular_length(report.irb_start, report.irb_end, genome.length)
                
                # Invariant: IRa_length == IRb_length (tolerance 0)
                if ira_len != irb_len:
                    invariant_errors.append(f"ir_length_mismatch:{ira_len}!={irb_len}")
                else:
                    res.ir_length = ira_len
                
                # Invariant: total regions == genome length (if LSC/SSC also present)
                if report.lsc_start is not None and report.ssc_start is not None:
                    lsc_len = circular_length(report.lsc_start, report.lsc_end, genome.length)
                    ssc_len = circular_length(report.ssc_start, report.ssc_end, genome.length)
                    total = lsc_len + ssc_len + ira_len + irb_len
                    if total != genome.length:
                        invariant_errors.append(f"total_mismatch:{total}!={genome.length}")
            
            if invariant_errors:
                # === SALVAGE ATTEMPT ===
                if salvage_on_invariant and report.detection_method == 'annotation':
                    salvaged_report, salvaged = _attempt_salvage(genome, 'annotation')
                    
                    if salvaged:
                        # Salvage successful - use salvaged report
                        report = salvaged_report
                        res.status = "success"
                        res.notes = _add_note(res.notes, "warn:annotation_invariant_failed_salvaged")
                        res.detection_method = report.detection_method
                        res.confidence = report.confidence.value if report.confidence else None
                        
                        # Recalculate IR length from salvaged report
                        ira_len = circular_length(report.ira_start, report.ira_end, genome.length)
                        irb_len = circular_length(report.irb_start, report.irb_end, genome.length)
                        res.ir_length = ira_len if ira_len == irb_len else None
                        
                        # Continue to rendering
                    else:
                        # Salvage failed
                        res.status = "error"
                        res.error_msg = "Invariant violations"
                        res.notes = _add_note(res.notes, "err:" + ",".join(invariant_errors))
                        res.ir_length = None
                        signal.alarm(0)
                        res.time_taken = time.time() - t0
                        return res
                else:
                    # Strict mode or non-annotation failure
                    res.status = "error"
                    res.error_msg = "Invariant violations"
                    res.notes = _add_note(res.notes, "err:" + ",".join(invariant_errors))
                    res.ir_length = None
                    signal.alarm(0)
                    res.time_taken = time.time() - t0
                    return res
        else:
            # status in {absent, unknown, invalid, etc} => no IR length
            res.ir_length = None
        
        # 4. Render (only if no invariant errors)
        layout_engine = CircularLayout()
        layout_result = layout_engine.layout(genome, show_gc=True)
        
        svg_content = render_svg(
            layout_result,
            title=f"{genome.name}",
            length=genome.length,
            provenance=f"Generated by cpvis v{__version__}",
            show_legend=True
        )
        
        svg_file.write_text(svg_content)
        
        res.output_files = {
            "svg": str(svg_file),
            "report": str(rpt_file)
        }
        res.status = "success"
        
        # Ensure notes is never empty - use "ok" if no notes or only warnings
        if not res.notes or res.notes.startswith("warn:"):
            # If we have warnings, keep them; otherwise set to "ok"
            if not res.notes:
                res.notes = "ok"
        
        # Cancel alarm
        signal.alarm(0)
        
    except TimeoutError as e:
        res.status = "failed"
        res.error_msg = str(e)
        res.notes = "fail:timeout"
        signal.alarm(0)
    except Exception as e:
        import traceback
        res.status = "failed"  # Unexpected exception
        res.error_msg = f"{type(e).__name__}: {str(e)}"
        res.notes = f"fail:{type(e).__name__}"
        signal.alarm(0)

    res.time_taken = time.time() - t0
    return res
