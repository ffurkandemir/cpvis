"""
Tests for batch processing summary and preflight validation.
Ensures status taxonomy is correct and preflight works without BioPython.
"""

import pytest
from pathlib import Path
import json
import tempfile
from unittest.mock import patch, MagicMock


def test_summary_counts_include_skipped(tmp_path):
    """
    Verify summary counts are correct:
    - total == len(results)
    - resolved == success + skipped + error + failed
    - failed only counts status="failed"
    """
    from cpvis.batch import BatchProcessor
    
    # Create test GenBank files
    test_dir = tmp_path / "genomes"
    test_dir.mkdir()
    
    # Create minimal valid GenBank file
    valid_gbk = test_dir / "valid.gbk"
    valid_gbk.write_text("""LOCUS       VALID001              150000 bp    DNA     circular PLN 01-JAN-2026
DEFINITION  Test valid genome.
ACCESSION   VALID001
VERSION     VALID001.1
ORIGIN      
        1 atcgatcgat cgtagctagc tagctagcta gctagctagc tagctagcta gctagctagc
//
""")
    
    # Create too-large genome (LOCUS declares >2M bp)
    large_gbk = test_dir / "large.gbk"
    large_gbk.write_text("""LOCUS       LARGE001             3000000 bp    DNA     circular PLN 01-JAN-2026
DEFINITION  Test large genome.
ACCESSION   LARGE001
VERSION     LARGE001.1
ORIGIN      
        1 atcgatcgat
//
""")
    
    # Create too-small genome
    small_gbk = test_dir / "small.gbk"
    small_gbk.write_text("""LOCUS       SMALL001                5000 bp    DNA     circular PLN 01-JAN-2026
DEFINITION  Test small genome.
ACCESSION   SMALL001
VERSION     SMALL001.1
ORIGIN      
        1 atcgatcgat
//
""")
    
    # Process with BatchProcessor
    output_dir = tmp_path / "output"
    bp = BatchProcessor(
        output_dir=output_dir,
        jobs=1,
        min_genome_length=10000,
        max_genome_length=2000000,
        skip_on_preflight_fail=True,
    )
    bp.add_from_directory(test_dir)
    results = bp.run(report_json=True)
    
    # Read JSON report
    json_path = output_dir / "reports" / "batch_report.json"
    assert json_path.exists()
    
    with open(json_path) as f:
        report = json.load(f)
    
    summary = report['summary']
    
    # Check invariants
    assert summary['total'] == len(results), "total must equal len(results)"
    assert summary['total'] == 3, "Should have 3 genomes"
    
    # Check status counts
    assert summary['skipped'] == 2, "Should skip 2 genomes (too large + too small)"
    assert summary['failed'] == 0, "No unexpected failures"
    
    # Check resolved count
    expected_resolved = summary['success'] + summary['skipped'] + summary['error'] + summary['failed']
    assert summary['resolved'] == expected_resolved, "resolved = success + skipped + error + failed"


def test_skipped_is_not_failed_in_md_and_json(tmp_path):
    """
    Verify skipped genomes are NOT counted as failed in reports.
    """
    from cpvis.batch import BatchProcessor
    
    test_dir = tmp_path / "genomes"
    test_dir.mkdir()
    
    # Create too-large genome
    large_gbk = test_dir / "large.gbk"
    large_gbk.write_text("""LOCUS       LARGE001             3000000 bp    DNA     circular PLN 01-JAN-2026
DEFINITION  Test large genome.
ACCESSION   LARGE001
VERSION     LARGE001.1
ORIGIN      
        1 atcgatcgat
//
""")
    
    output_dir = tmp_path / "output"
    bp = BatchProcessor(
        output_dir=output_dir,
        jobs=1,
        min_genome_length=10000,
        max_genome_length=2000000,
        skip_on_preflight_fail=True,
    )
    bp.add_from_directory(test_dir)
    results = bp.run(report_json=True)
    
    # Check JSON
    json_path = output_dir / "reports" / "batch_report.json"
    with open(json_path) as f:
        report = json.load(f)
    
    assert report['summary']['skipped'] == 1, "Should have 1 skipped"
    assert report['summary']['failed'] == 0, "Skipped should NOT be counted as failed"
    
    # Check result status
    assert len(report['results']) == 1
    assert report['results'][0]['status'] == "skipped"
    
    # Check Markdown
    md_path = output_dir / "reports" / "batch_report.md"
    assert md_path.exists()
    md_content = md_path.read_text()
    
    # Verify summary section shows skipped separately
    assert "**Skipped**: 1" in md_content
    assert "**Failed**: 0" in md_content
    
    # Verify table shows skipped status
    assert "| large.gbk |" in md_content
    assert "| skipped |" in md_content


def test_preflight_skips_without_biopython_parse(tmp_path, monkeypatch):
    """
    Verify preflight truly skips large genomes WITHOUT calling BioPython's SeqIO.
    If SeqIO.read is called, test should fail.
    """
    from cpvis.batch import BatchProcessor
    
    test_dir = tmp_path / "genomes"
    test_dir.mkdir()
    
    # Create too-large genome
    large_gbk = test_dir / "large.gbk"
    large_gbk.write_text("""LOCUS       LARGE001             3000000 bp    DNA     circular PLN 01-JAN-2026
DEFINITION  Test large genome.
ACCESSION   LARGE001
VERSION     LARGE001.1
ORIGIN      
        1 atcgatcgat cgtagctagc tagctagcta gctagctagc
//
""")
    
    # Monkeypatch parse_genbank to track if it's called
    called = {"parse_genbank": False}
    
    original_parse = None
    try:
        from cpvis.io import genbank
        original_parse = genbank.parse_genbank
        
        def mock_parse(*args, **kwargs):
            called["parse_genbank"] = True
            return original_parse(*args, **kwargs)
        
        monkeypatch.setattr("cpvis.io.genbank.parse_genbank", mock_parse)
    except:
        pytest.skip("Cannot monkeypatch parse_genbank")
    
    output_dir = tmp_path / "output"
    bp = BatchProcessor(
        output_dir=output_dir,
        jobs=1,
        min_genome_length=10000,
        max_genome_length=2000000,
        skip_on_preflight_fail=True,
    )
    bp.add_from_directory(test_dir)
    results = bp.run()
    
    # Verify skipped
    assert len(results) == 1
    assert results[0].status == "skipped"
    assert "genome_too_large" in results[0].notes
    
    # CRITICAL: parse_genbank should NOT have been called
    assert not called["parse_genbank"], "BioPython parse should NOT be called for preflight skip"


def test_notes_are_never_empty(tmp_path):
    """
    Verify all results have non-empty notes field.
    Success should have 'ok', skipped should have 'skip:...', etc.
    """
    from cpvis.batch import BatchProcessor
    
    test_dir = tmp_path / "genomes"
    test_dir.mkdir()
    
    # Create too-large genome
    large_gbk = test_dir / "large.gbk"
    large_gbk.write_text("""LOCUS       LARGE001             3000000 bp    DNA     circular PLN 01-JAN-2026
DEFINITION  Test large genome.
ACCESSION   LARGE001
VERSION     LARGE001.1
ORIGIN      
        1 atcgatcgat
//
""")
    
    output_dir = tmp_path / "output"
    bp = BatchProcessor(
        output_dir=output_dir,
        jobs=1,
        min_genome_length=10000,
        max_genome_length=2000000,
        skip_on_preflight_fail=True,
    )
    bp.add_from_directory(test_dir)
    results = bp.run(report_json=True)
    
    # Check all results have notes
    for r in results:
        assert r.notes, f"Result {r.input_source} has empty notes"
        assert isinstance(r.notes, str), f"Notes should be string"
        assert len(r.notes) > 0, f"Notes should not be empty string"
    
    # Check skipped has proper format
    skipped = [r for r in results if r.status == "skipped"]
    assert len(skipped) == 1
    assert skipped[0].notes.startswith("skip:"), "Skipped notes should start with 'skip:'"


def test_fast_locus_parser():
    """
    Test _fast_locus_length function with various LOCUS formats.
    """
    from cpvis.batch import _fast_locus_length
    
    # Test standard format
    with tempfile.NamedTemporaryFile(mode='w', suffix='.gbk', delete=False) as f:
        f.write("""LOCUS       NC_000001              150000 bp    DNA     circular PLN 01-JAN-2026
DEFINITION  Test genome.
//
""")
        f.flush()
        length = _fast_locus_length(Path(f.name))
        assert length == 150000, "Should parse standard LOCUS"
        Path(f.name).unlink()
    
    # Test compact format
    with tempfile.NamedTemporaryFile(mode='w', suffix='.gbk', delete=False) as f:
        f.write("""LOCUS       TEST 250000 bp DNA circular
//
""")
        f.flush()
        length = _fast_locus_length(Path(f.name))
        assert length == 250000, "Should parse compact LOCUS"
        Path(f.name).unlink()
    
    # Test with aa (amino acid) - should still parse
    with tempfile.NamedTemporaryFile(mode='w', suffix='.gbk', delete=False) as f:
        f.write("""LOCUS       PROTEIN                  500 aa    linear   01-JAN-2026
//
""")
        f.flush()
        length = _fast_locus_length(Path(f.name))
        assert length == 500, "Should parse aa format"
        Path(f.name).unlink()
    
    # Test missing LOCUS
    with tempfile.NamedTemporaryFile(mode='w', suffix='.gbk', delete=False) as f:
        f.write("""DEFINITION  No LOCUS line here.
//
""")
        f.flush()
        length = _fast_locus_length(Path(f.name))
        assert length is None, "Should return None for missing LOCUS"
        Path(f.name).unlink()


def test_configuration_in_json_report(tmp_path):
    """
    Verify configuration block is present in JSON report.
    """
    from cpvis.batch import BatchProcessor
    
    test_dir = tmp_path / "genomes"
    test_dir.mkdir()
    
    # Create minimal genome
    gbk = test_dir / "test.gbk"
    gbk.write_text("""LOCUS       TEST001               150000 bp    DNA     circular PLN 01-JAN-2026
DEFINITION  Test genome.
ACCESSION   TEST001
VERSION     TEST001.1
ORIGIN      
        1 atcgatcgat
//
""")
    
    output_dir = tmp_path / "output"
    bp = BatchProcessor(
        output_dir=output_dir,
        jobs=4,
        timeout=60,
        min_genome_length=50000,
        max_genome_length=500000,
        skip_on_preflight_fail=True,
        salvage_on_invariant=True,
    )
    bp.add_from_directory(test_dir)
    bp.run(report_json=True)
    
    # Read JSON
    json_path = output_dir / "reports" / "batch_report.json"
    with open(json_path) as f:
        report = json.load(f)
    
    # Check configuration block
    assert 'configuration' in report
    config = report['configuration']
    
    assert config['jobs'] == 4
    assert config['timeout'] == 60
    assert config['min_genome_length'] == 50000
    assert config['max_genome_length'] == 500000
    assert config['skip_on_preflight_fail'] is True
    assert config['salvage_on_invariant'] is True


def test_skipped_summary_section(tmp_path):
    """
    Verify Skipped Summary section appears in Markdown report.
    """
    from cpvis.batch import BatchProcessor
    
    test_dir = tmp_path / "genomes"
    test_dir.mkdir()
    
    # Create too-large genome
    large1 = test_dir / "large1.gbk"
    large1.write_text("""LOCUS       LARGE001             3000000 bp    DNA     circular PLN 01-JAN-2026
ORIGIN      
        1 atcgatcgat
//
""")
    
    large2 = test_dir / "large2.gbk"
    large2.write_text("""LOCUS       LARGE002             5000000 bp    DNA     circular PLN 01-JAN-2026
ORIGIN      
        1 atcgatcgat
//
""")
    
    # Create too-small genome
    small = test_dir / "small.gbk"
    small.write_text("""LOCUS       SMALL001                5000 bp    DNA     circular PLN 01-JAN-2026
ORIGIN      
        1 atcgatcgat
//
""")
    
    output_dir = tmp_path / "output"
    bp = BatchProcessor(
        output_dir=output_dir,
        jobs=1,
        min_genome_length=10000,
        max_genome_length=2000000,
        skip_on_preflight_fail=True,
    )
    bp.add_from_directory(test_dir)
    bp.run()
    
    # Check Markdown
    md_path = output_dir / "reports" / "batch_report.md"
    md_content = md_path.read_text()
    
    # Should have Skipped Summary section
    assert "## Skipped Summary" in md_content
    
    # Should show reason counts
    assert "genome_too_large" in md_content
    assert "genome_too_small" in md_content
    
    # Should have a table
    assert "| Reason | Count |" in md_content
