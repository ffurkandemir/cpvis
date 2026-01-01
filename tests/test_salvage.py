"""
Tests for salvage mode (invariant violation recovery).
"""

import pytest
from pathlib import Path
from unittest.mock import Mock, patch
from cpvis.batch import _attempt_salvage
from cpvis.plastome import RegionStatus


def test_salvage_only_for_annotation():
    """Salvage should only trigger for annotation method failures."""
    mock_genome = Mock()
    mock_genome.length = 150000
    
    # Non-annotation methods should return (None, False)
    report, success = _attempt_salvage(mock_genome, 'rrn_anchor')
    assert not success
    assert report is None
    
    report, success = _attempt_salvage(mock_genome, 'kmer_general')
    assert not success
    assert report is None


def test_salvage_success_scenario():
    """Test successful salvage with mock."""
    # This is a conceptual test - in real scenario we'd need actual genome with bad annotation
    # For now, we test the logic path exists
    from cpvis.batch import _attempt_salvage
    
    mock_genome = Mock()
    mock_genome.length = 150000
    
    # We can't easily test success without a real genome, but we can verify
    # the function is callable and returns expected types
    result = _attempt_salvage(mock_genome, 'annotation')
    
    assert isinstance(result, tuple)
    assert len(result) == 2
    # result[0] could be None or a report
    # result[1] is boolean


def test_salvage_integration_with_worker():
    """Test that salvage parameter flows through to worker."""
    # This tests the integration at CLI -> BatchProcessor -> worker level
    # We verify the parameter exists and is passed correctly
    from cpvis.batch import BatchProcessor
    from pathlib import Path
    
    # Create processor with salvage enabled
    processor = BatchProcessor(
        output_dir=Path("test_output"),
        salvage_on_invariant=True
    )
    
    assert processor.salvage_on_invariant is True
    
    # Create processor with salvage disabled
    processor2 = BatchProcessor(
        output_dir=Path("test_output"),
        salvage_on_invariant=False
    )
    
    assert processor2.salvage_on_invariant is False


def test_salvage_annotation_with_real_file():
    """Test salvage with a real genome file if available."""
    example_dir = Path("examples/genomes")
    
    if example_dir.exists():
        files = list(example_dir.glob("*.gbk"))
        if files:
            from cpvis.io.genbank import parse_genbank
            
            # Parse a real genome
            genome = parse_genbank(files[0])
            
            # Attempt salvage (even if annotation is OK, function should not crash)
            report, success = _attempt_salvage(genome, 'annotation')
            
            # Should return valid tuple
            assert isinstance(success, bool)
            # If success, report should not be None
            if success:
                assert report is not None
