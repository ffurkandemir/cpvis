"""
Tests for batch report consistency between JSON and Markdown formats.
Ensures deterministic notes, proper status taxonomy, and counter invariants.
"""

import json
import tempfile
from pathlib import Path

import pytest

from cpvis.batch import BatchProcessor


def test_json_and_markdown_consistency():
    """Ensure JSON and Markdown reports contain consistent data."""
    with tempfile.TemporaryDirectory() as tmpdir:
        # Create a minimal test GenBank file
        test_dir = Path(tmpdir) / "genomes"
        test_dir.mkdir()
        
        gbk_content = """LOCUS       TEST_GENOME        120000 bp    DNA     circular PLN 01-JAN-2026
DEFINITION  Test genome for consistency check.
ACCESSION   TEST001
VERSION     TEST001.1
KEYWORDS    .
SOURCE      Test organism
  ORGANISM  Test organism
            Unclassified.
FEATURES             Location/Qualifiers
     source          1..120000
                     /organism="Test organism"
     gene            1..1000
                     /gene="psbA"
//
"""
        gbk_file = test_dir / "test001.gbk"
        gbk_file.write_text(gbk_content)
        
        # Process
        output_dir = Path(tmpdir) / "output"
        processor = BatchProcessor(
            output_dir=output_dir,
            jobs=1,
            timeout=30,
            min_genome_length=10000,
            max_genome_length=2000000,
        )
        processor.add_from_directory(test_dir, recursive=False)
        results = processor.run(report_json=True)
        
        # Load reports
        json_path = output_dir / "reports" / "batch_report.json"
        md_path = output_dir / "reports" / "batch_report.md"
        
        assert json_path.exists(), "JSON report should exist"
        assert md_path.exists(), "Markdown report should exist"
        
        with open(json_path) as f:
            json_data = json.load(f)
        
        with open(md_path) as f:
            md_content = f.read()
        
        # Check JSON structure
        assert "summary" in json_data
        assert "configuration" in json_data
        assert "results" in json_data
        
        summary = json_data["summary"]
        config = json_data["configuration"]
        
        # Check configuration block in both reports
        assert config["jobs"] == 1
        assert config["timeout"] == 30
        assert config["min_genome_length"] == 10000
        assert config["max_genome_length"] == 2000000
        assert "Configuration" in md_content or "## Configuration" in md_content
        
        # Check summary counters in both reports
        assert summary["total"] == len(json_data["results"])
        assert f"**Total genomes**: {summary['total']}" in md_content or f"Total: {summary['total']}" in md_content


def test_notes_are_deterministic():
    """Ensure all results have deterministic notes with proper prefixes."""
    with tempfile.TemporaryDirectory() as tmpdir:
        test_dir = Path(tmpdir) / "genomes"
        test_dir.mkdir()
        
        # Create genomes: normal, too small, too large
        genomes = [
            ("normal.gbk", 120000),
            ("small.gbk", 5000),
            ("large.gbk", 3000000),
        ]
        
        for name, length in genomes:
            gbk_content = f"""LOCUS       {name.replace('.gbk', '').upper():<16} {length:>7} bp    DNA     circular PLN 01-JAN-2026
DEFINITION  Test genome.
ACCESSION   {name.replace('.gbk', '').upper()}
VERSION     {name.replace('.gbk', '').upper()}.1
KEYWORDS    .
SOURCE      Test organism
  ORGANISM  Test organism
            Unclassified.
FEATURES             Location/Qualifiers
     source          1..{length}
                     /organism="Test organism"
     gene            1..1000
                     /gene="psbA"
//
"""
            (test_dir / name).write_text(gbk_content)
        
        # Process
        output_dir = Path(tmpdir) / "output"
        processor = BatchProcessor(
            output_dir=output_dir,
            jobs=1,
            timeout=30,
            min_genome_length=10000,
            max_genome_length=2000000,
        )
        processor.add_from_directory(test_dir, recursive=False)
        results = processor.run(report_json=False)
        
        # Check notes patterns
        for result in results:
            assert result.notes, f"Result {result.input_source} has empty notes"
            
            # Check prefix patterns based on status
            if result.status == "success":
                # Success can ONLY have: ok or warn:*
                # Download/cache provenance must be in input_origin field, NOT notes
                assert (result.notes == "ok" or 
                        result.notes.startswith("warn:")), \
                        f"Success notes must be 'ok' or 'warn:*', got: {result.notes}"
                # Ensure no download/cache in notes
                assert "download" not in result.notes.lower(), \
                    f"Success notes must not contain 'download', got: {result.notes}"
                assert "cache" not in result.notes.lower(), \
                    f"Success notes must not contain 'cache', got: {result.notes}"
            elif result.status == "skipped":
                assert result.notes.startswith("skip:"), f"Skipped must have skip: prefix, got: {result.notes}"
            elif result.status == "error":
                assert result.notes.startswith("err:"), f"Error must have err: prefix, got: {result.notes}"
            elif result.status == "failed":
                assert result.notes.startswith("fail:"), f"Failed must have fail: prefix, got: {result.notes}"


def test_status_taxonomy_separation():
    """Ensure skipped is not counted as failed in summary."""
    import shutil
    
    with tempfile.TemporaryDirectory() as tmpdir:
        test_dir = Path(tmpdir) / "genomes"
        test_dir.mkdir()
        
        # Use real example genomes
        example_dir = Path("examples/genomes")
        if example_dir.exists():
            # Copy one success genome
            shutil.copy(example_dir / "NC_037507_1.gbk", test_dir / "success.gbk")
            
            # Create a too-small genome by copying and modifying LOCUS
            with open(example_dir / "NC_037507_1.gbk") as f:
                content = f.read()
            # Change to 5000 bp (below 10000 threshold)
            content = content.replace("120304 bp", "5000 bp")
            (test_dir / "skip.gbk").write_text(content)
        else:
            pytest.skip("Example genomes not available")
        
        # Process
        output_dir = Path(tmpdir) / "output"
        processor = BatchProcessor(
            output_dir=output_dir,
            jobs=1,
            timeout=30,
            min_genome_length=10000,
            max_genome_length=2000000,
        )
        processor.add_from_directory(test_dir, recursive=False)
        results = processor.run(report_json=True)
        
        # Load JSON
        json_path = output_dir / "reports" / "batch_report.json"
        with open(json_path) as f:
            json_data = json.load(f)
        
        summary = json_data["summary"]
        
        # Check counts
        assert summary["total"] == 2
        assert summary["success"] == 1
        assert summary["skipped"] == 1
        assert summary["failed"] == 0, "Skipped should NOT be counted as failed"
        assert summary["error"] == 0


def test_summary_counter_invariants():
    """Ensure summary counters satisfy invariants."""
    with tempfile.TemporaryDirectory() as tmpdir:
        test_dir = Path(tmpdir) / "genomes"
        test_dir.mkdir()
        
        # Multiple genomes
        for i in range(5):
            gbk_content = f"""LOCUS       TEST{i:03d}            120000 bp    DNA     circular PLN 01-JAN-2026
DEFINITION  Test genome {i}.
ACCESSION   TEST{i:03d}
VERSION     TEST{i:03d}.1
KEYWORDS    .
SOURCE      Test organism
  ORGANISM  Test organism
            Unclassified.
FEATURES             Location/Qualifiers
     source          1..120000
//
"""
            (test_dir / f"test{i:03d}.gbk").write_text(gbk_content)
        
        # Process
        output_dir = Path(tmpdir) / "output"
        processor = BatchProcessor(
            output_dir=output_dir,
            jobs=2,
            timeout=30,
        )
        processor.add_from_directory(test_dir, recursive=False)
        results = processor.run(report_json=True)
        
        # Load JSON
        json_path = output_dir / "reports" / "batch_report.json"
        with open(json_path) as f:
            json_data = json.load(f)
        
        summary = json_data["summary"]
        
        # Invariant checks
        assert summary["total"] == len(json_data["results"]), "total must equal len(results)"
        
        # Resolved = inputs successfully resolved to genome records (excludes unresolved/download_error/input_missing)
        # For this test all should be resolved since files exist
        assert summary["resolved"] >= summary["success"], "resolved should be at least success count"


if __name__ == "__main__":
    test_json_and_markdown_consistency()
    print("✓ test_json_and_markdown_consistency passed")
    
    test_notes_are_deterministic()
    print("✓ test_notes_are_deterministic passed")
    
    test_status_taxonomy_separation()
    print("✓ test_status_taxonomy_separation passed")
    
    test_summary_counter_invariants()
    print("✓ test_summary_counter_invariants passed")
    
    print("\nAll report consistency tests passed!")
