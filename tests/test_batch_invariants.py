"""
Test batch reporting consistency and IR length calculation invariants.
These tests are genome-independent and rely only on coordinate mathematics.
"""

import tempfile
import json
from pathlib import Path


def test_batch_report_counts():
    """Test that batch report counts are consistent."""
    from cpvis.batch import BatchProcessor, BatchResult
    
    with tempfile.TemporaryDirectory() as tmpdir:
        output_dir = Path(tmpdir) / "outputs"
        processor = BatchProcessor(
            output_dir=output_dir,
            jobs=1,
            timeout=30,
            ir_mode="auto"
        )
        
        # Create mock results
        results = [
            BatchResult(input_source="genome_a.gbk", accession="ACC_001", status="success", ir_length=25000),
            BatchResult(input_source="genome_b.gbk", accession="ACC_002", status="error", error_msg="test error"),
            BatchResult(input_source="genome_c.gbk", accession="ACC_003", status="success", ir_length=None),
        ]
        
        # Generate reports
        processor._generate_batch_report(results, report_json=True)
        
        # Check JSON report
        json_file = output_dir / "reports" / "batch_report.json"
        assert json_file.exists(), "JSON report should exist"
        
        with open(json_file) as f:
            data = json.load(f)
        
        # Validate counts
        assert data["summary"]["total"] == len(results), "Total count mismatch"
        assert data["summary"]["total"] == len(data["results"]), "Results count mismatch"
        
        # New invariant: resolved = success + skipped + error + failed
        expected_resolved = (
            data["summary"]["success"] + 
            data["summary"]["skipped"] + 
            data["summary"]["error"] + 
            data["summary"]["failed"]
        )
        assert data["summary"]["resolved"] == expected_resolved, "Resolved count should equal success + skipped + error + failed"
        
        # Check MD report exists
        md_file = output_dir / "reports" / "batch_report.md"
        assert md_file.exists(), "Markdown report should exist"


def test_ir_length_from_coords_only():
    """
    Test that IR length in batch report is calculated ONLY from final coordinates,
    not from intermediate seed/candidate values. This is genome-independent.
    """
    from cpvis.batch import BatchProcessor
    from cpvis.plastome import RegionStatus, circular_length
    import shutil
    
    with tempfile.TemporaryDirectory() as tmpdir:
        # Copy test genomes
        test_dir = Path(tmpdir) / "test_genomes"
        test_dir.mkdir()
        
        examples_dir = Path(__file__).parent.parent / "examples" / "genomes"
        if examples_dir.exists():
            # Copy first 3 genomes
            for gbk_file in list(examples_dir.glob("*.gbk"))[:3]:
                shutil.copy(gbk_file, test_dir)
        
        if len(list(test_dir.glob("*.gbk"))) == 0:
            return  # Skip if no test files
        
        output_dir = Path(tmpdir) / "outputs"
        processor = BatchProcessor(
            output_dir=output_dir,
            jobs=1,
            timeout=30,
            ir_mode="auto"
        )
        
        processor.add_from_directory(test_dir, recursive=False)
        results = processor.run(report_json=True)
        
        # Load JSON report
        json_file = output_dir / "reports" / "batch_report.json"
        with open(json_file) as f:
            data = json.load(f)
        
        # For each result with detected/annotated status
        for result_data in data["results"]:
            status_str = result_data["status"]
            reported_ir_length = result_data.get("ir_length")
            
            # Get corresponding TSV report
            input_name = Path(result_data["input_source"]).stem
            tsv_file = output_dir / "reports" / f"{input_name}_report.tsv"
            
            if not tsv_file.exists():
                continue
            
            # Parse TSV to get coordinates
            tsv_data = {}
            with open(tsv_file) as f:
                for line in f:
                    if line.startswith("#") or not line.strip():
                        continue
                    if "\t" in line:
                        key, val = line.strip().split("\t", 1)
                        tsv_data[key] = val
            
            status = tsv_data.get("status", "")
            
            if status in ("annotated", "detected"):
                # Must have IRa coordinates
                ira_start = tsv_data.get("IRa_start")
                ira_end = tsv_data.get("IRa_end")
                irb_start = tsv_data.get("IRb_start")
                irb_end = tsv_data.get("IRb_end")
                genome_length = int(tsv_data.get("genome_length", 0))
                
                if ira_start == "NA" or ira_end == "NA":
                    # Coordinates missing => ir_length should be None
                    assert reported_ir_length is None, f"Missing coords but ir_length={reported_ir_length}"
                else:
                    # Calculate from coordinates
                    ira_s = int(ira_start)
                    ira_e = int(ira_end)
                    irb_s = int(irb_start)
                    irb_e = int(irb_end)
                    
                    ira_len = circular_length(ira_s, ira_e, genome_length)
                    irb_len = circular_length(irb_s, irb_e, genome_length)
                    
                    # Invariant: IRa == IRb
                    # If they don't match, worker should have caught it and set status=error
                    if ira_len != irb_len:
                        # This genome should have been marked as error
                        assert result_data["status"] == "error", \
                            f"IRa {ira_len} != IRb {irb_len} but status is {result_data['status']}"
                        assert reported_ir_length is None, "IR length should be None for error status"
                        continue  # Skip this genome
                    
                    # Reported ir_length must match
                    assert reported_ir_length == ira_len, f"Reported {reported_ir_length} != calculated {ira_len}"
            else:
                # status in {absent, unknown, invalid, error} => ir_length should be None
                assert reported_ir_length is None, f"Status {status} but ir_length={reported_ir_length}"


def test_wrap_math():
    """
    Test that wrap coordinate mathematics is correct.
    For any region with wraps=yes, linearized_segments should sum to region length.
    """
    from cpvis.batch import BatchProcessor
    from cpvis.plastome import circular_length
    import shutil
    
    with tempfile.TemporaryDirectory() as tmpdir:
        test_dir = Path(tmpdir) / "test_genomes"
        test_dir.mkdir()
        
        examples_dir = Path(__file__).parent.parent / "examples" / "genomes"
        if examples_dir.exists():
            # Copy genomes
            for gbk_file in list(examples_dir.glob("*.gbk"))[:5]:
                shutil.copy(gbk_file, test_dir)
        
        if len(list(test_dir.glob("*.gbk"))) == 0:
            return
        
        output_dir = Path(tmpdir) / "outputs"
        processor = BatchProcessor(
            output_dir=output_dir,
            jobs=1,
            timeout=30,
            ir_mode="auto"
        )
        
        processor.add_from_directory(test_dir, recursive=False)
        processor.run()
        
        # Check TSV reports for wrap regions
        found_wrap = False
        for tsv_file in (output_dir / "reports").glob("*_report.tsv"):
            tsv_data = {}
            with open(tsv_file) as f:
                for line in f:
                    if line.startswith("#") or not line.strip():
                        continue
                    if "\t" in line:
                        key, val = line.strip().split("\t", 1)
                        tsv_data[key] = val
            
            genome_length = int(tsv_data.get("genome_length", 0))
            
            # Check each region
            for region_name in ["LSC", "SSC", "IRa", "IRb"]:
                wraps = tsv_data.get(f"{region_name}_wraps")
                if wraps == "yes":
                    found_wrap = True
                    
                    # Get coordinates
                    start = int(tsv_data.get(f"{region_name}_start", 0))
                    end = int(tsv_data.get(f"{region_name}_end", 0))
                    reported_length = int(tsv_data.get(f"{region_name}_length", 0))
                    
                    # Calculate using circular_length
                    calc_length = circular_length(start, end, genome_length)
                    
                    assert calc_length == reported_length, \
                        f"{region_name} wrap: calculated {calc_length} != reported {reported_length}"
                    
                    # Check linearized segments if present
                    segments_str = tsv_data.get(f"{region_name}_linearized_segments")
                    if segments_str:
                        # Parse: "[start1, end1) and [start2, end2)"
                        # Extract numbers
                        import re
                        numbers = re.findall(r'\d+', segments_str)
                        if len(numbers) == 4:
                            s1, e1, s2, e2 = map(int, numbers)
                            segment1_len = e1 - s1
                            segment2_len = e2 - s2
                            total_segments = segment1_len + segment2_len
                            
                            assert total_segments == reported_length, \
                                f"{region_name} segments {total_segments} != length {reported_length}"


def test_no_placeholder_leak():
    """
    Verify that IR length comes only from coordinates, not from intermediate values.
    This is a mathematical check: recalculate from coords and compare.
    """
    from cpvis.batch import BatchProcessor
    from cpvis.plastome import circular_length
    import shutil
    
    with tempfile.TemporaryDirectory() as tmpdir:
        test_dir = Path(tmpdir) / "test_genomes"
        test_dir.mkdir()
        
        examples_dir = Path(__file__).parent.parent / "examples" / "genomes"
        if examples_dir.exists():
            for gbk_file in list(examples_dir.glob("*.gbk"))[:3]:
                shutil.copy(gbk_file, test_dir)
        
        if len(list(test_dir.glob("*.gbk"))) == 0:
            return
        
        output_dir = Path(tmpdir) / "outputs"
        processor = BatchProcessor(
            output_dir=output_dir,
            jobs=1,
            timeout=30,
            ir_mode="auto"
        )
        
        processor.add_from_directory(test_dir, recursive=False)
        results = processor.run(report_json=True)
        
        # Load JSON
        json_file = output_dir / "reports" / "batch_report.json"
        with open(json_file) as f:
            data = json.load(f)
        
        # For each result, recalculate IR length from TSV coords
        for result_data in data["results"]:
            if result_data["status"] not in ("success", "error"):
                continue
            
            input_name = Path(result_data["input_source"]).stem
            tsv_file = output_dir / "reports" / f"{input_name}_report.tsv"
            
            tsv_data = {}
            with open(tsv_file) as f:
                for line in f:
                    if line.startswith("#") or not line.strip():
                        continue
                    if "\t" in line:
                        key, val = line.strip().split("\t", 1)
                        tsv_data[key] = val
            
            status = tsv_data.get("status", "")
            if status not in ("annotated", "detected"):
                continue
            
            ira_start = tsv_data.get("IRa_start")
            ira_end = tsv_data.get("IRa_end")
            genome_length = int(tsv_data.get("genome_length", 0))
            
            if ira_start != "NA" and ira_end != "NA":
                # Recalculate
                recalc_length = circular_length(int(ira_start), int(ira_end), genome_length)
                reported = result_data.get("ir_length")
                
                # Check if this is an error case (invariant violation)
                if result_data["status"] == "error":
                    # IR length should be None for errors
                    assert reported is None, f"Error status but ir_length={reported}"
                    continue
                
                # For success status, must match exactly (no intermediate seed values allowed)
                assert reported == recalc_length, \
                    f"IR length mismatch: reported={reported}, recalculated={recalc_length}"


if __name__ == "__main__":
    test_batch_report_counts()
    print("✓ test_batch_report_counts passed")
    
    test_ir_length_from_coords_only()
    print("✓ test_ir_length_from_coords_only passed")
    
    test_wrap_math()
    print("✓ test_wrap_math passed")
    
    test_no_placeholder_leak()
    print("✓ test_no_placeholder_leak passed")
    
    print("\n✓ All invariant tests passed")
