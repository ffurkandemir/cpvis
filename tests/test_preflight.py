"""
Tests for preflight validation (genome-independent checks).
"""

import pytest
from pathlib import Path
from cpvis.batch import _preflight_check


def test_preflight_with_real_files():
    """Test preflight with real genome files if available."""
    example_dir = Path("examples/genomes")
    
    if not example_dir.exists():
        pytest.skip("examples/genomes not available")
    
    files = list(example_dir.glob("*.gbk"))
    if not files:
        pytest.skip("No genome files found")
    
    test_file = files[0]
    
    # Should pass with wide range
    passed, reason, length = _preflight_check(test_file, min_len=1000, max_len=10000000)
    assert passed
    assert length is not None
    assert length > 1000
    
    # Should fail if min > actual length
    passed, reason, _ = _preflight_check(test_file, min_len=length + 1, max_len=10000000)
    assert not passed
    assert "genome_too_small" in reason
    
    # Should fail if max < actual length
    passed, reason, _ = _preflight_check(test_file, min_len=1000, max_len=length - 1)
    assert not passed
    assert "genome_too_large" in reason


def test_preflight_parse_fail(tmp_path):
    """Invalid files should fail preflight with parse error."""
    invalid_gbk = tmp_path / "invalid.gbk"
    invalid_gbk.write_text("This is not a valid GenBank file!")
    
    passed, reason, length = _preflight_check(invalid_gbk, min_len=10000, max_len=2000000)
    
    assert not passed
    assert "parse_failed" in reason
    assert length is None


def test_preflight_with_test_data():
    """Test preflight with test data if available."""
    test_dir = Path("test_data/genomes")
    
    if not test_dir.exists():
        pytest.skip("test_data/genomes not available")
    
    files = list(test_dir.glob("*.gbk"))
    if len(files) < 3:
        pytest.skip("Not enough test files")
    
    # Find files of different sizes
    file_sizes = [(f, _get_declared_length(f)) for f in files[:10]]
    file_sizes = [(f, l) for f, l in file_sizes if l is not None]
    
    if file_sizes:
        smallest_file, smallest_len = min(file_sizes, key=lambda x: x[1])
        largest_file, largest_len = max(file_sizes, key=lambda x: x[1])
        
        # Test with threshold that should pass
        passed, reason, length = _preflight_check(
            smallest_file, min_len=smallest_len - 1000, max_len=smallest_len + 1000
        )
        assert passed
        
        # Test with threshold that should fail (too large)
        if smallest_len > 5000:
            passed, reason, length = _preflight_check(
                smallest_file, min_len=10, max_len=smallest_len - 1000
            )
            assert not passed
            assert "genome_too_large" in reason


def _get_declared_length(gbk_file: Path) -> int:
    """Helper to parse length from real genome."""
    try:
        from cpvis.io.genbank import parse_genbank
        genome = parse_genbank(gbk_file)
        return genome.length
    except:
        return None
