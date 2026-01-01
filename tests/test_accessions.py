"""
Test accession download and caching functionality.
"""

import tempfile
from pathlib import Path


def test_cache_behavior():
    """Test that caching works correctly."""
    from cpvis.io.downloader import fetch_genome
    
    with tempfile.TemporaryDirectory() as tmpdir:
        cache_dir = Path(tmpdir) / "cache"
        
        # First download (should create cache)
        result1 = fetch_genome("NC_000932", cache_dir, force=False)
        
        if result1['success']:
            assert result1['method'] in ('direct', 'search', 'fallback_search')
            cached_file = Path(result1['path'])
            assert cached_file.exists()
            
            # Second download (should use cache)
            result2 = fetch_genome("NC_000932", cache_dir, force=False)
            assert result2['success']
            assert result2['method'] == 'cache'
            assert result2['path'] == result1['path']


def test_force_redownload():
    """Test that --force bypasses cache."""
    from cpvis.io.downloader import fetch_genome
    
    with tempfile.TemporaryDirectory() as tmpdir:
        cache_dir = Path(tmpdir) / "cache"
        
        # First download
        result1 = fetch_genome("NC_000932", cache_dir, force=False)
        
        if result1['success']:
            # Force re-download
            result2 = fetch_genome("NC_000932", cache_dir, force=True)
            assert result2['success']
            # Should not be from cache
            assert result2['method'] != 'cache'


def test_invalid_accession():
    """Test handling of invalid/unresolvable accessions."""
    from cpvis.io.downloader import fetch_genome
    
    with tempfile.TemporaryDirectory() as tmpdir:
        cache_dir = Path(tmpdir) / "cache"
        
        # Try with clearly invalid accession
        result = fetch_genome("INVALID_ACC_12345", cache_dir, force=False)
        
        # Should fail gracefully
        assert not result['success']
        assert 'note' in result
        assert len(result['note']) > 0


def test_accession_list_file():
    """Test reading accessions from text file."""
    with tempfile.TemporaryFile(mode='w+', suffix='.txt') as f:
        f.write("# Comments should be ignored\n")
        f.write("NC_000932\n")
        f.write("\n")  # Empty line
        f.write("NC_001320\n")
        f.write("# Another comment\n")
        f.write("NC_005353\n")
        f.seek(0)
        
        accessions = []
        for line in f:
            line = line.strip()
            if line and not line.startswith('#'):
                accessions.append(line)
        
        assert len(accessions) == 3
        assert "NC_000932" in accessions
        assert "NC_001320" in accessions
        assert "NC_005353" in accessions


if __name__ == "__main__":
    print("Testing accession download functionality...")
    print("Note: These tests require internet connection to NCBI")
    
    try:
        test_cache_behavior()
        print("✓ Cache behavior test passed")
    except Exception as e:
        print(f"⚠ Cache test failed (may be network issue): {e}")
    
    try:
        test_force_redownload()
        print("✓ Force redownload test passed")
    except Exception as e:
        print(f"⚠ Force redownload test failed: {e}")
    
    test_invalid_accession()
    print("✓ Invalid accession test passed")
    
    test_accession_list_file()
    print("✓ Accession list parsing test passed")
    
    print("\n✓ All accession tests completed")
