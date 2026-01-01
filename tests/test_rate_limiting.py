"""
Tests for rate limiting and HTTP 429 error handling.
Mock network layer to ensure deterministic offline tests.
"""

import tempfile
from pathlib import Path
from unittest.mock import patch, MagicMock
from urllib.error import HTTPError

import pytest

from cpvis.io.downloader import fetch_genome


def test_http_429_classification():
    """Test that HTTP 429 errors are classified as fail:rate_limited."""
    with tempfile.TemporaryDirectory() as tmpdir:
        cache_dir = Path(tmpdir) / "cache"
        cache_dir.mkdir()
        
        # Mock Entrez.efetch to raise HTTP 429
        def mock_efetch_429(*args, **kwargs):
            raise HTTPError("http://test", 429, "Too Many Requests", {}, None)
        
        with patch('cpvis.io.downloader.Entrez.efetch', side_effect=mock_efetch_429):
            result = fetch_genome("NC_000932", cache_dir, force=False)
            
            assert result['success'] is False, "HTTP 429 should result in failure"
            assert "429" in result['note'], f"Error note should mention 429, got: {result['note']}"


def test_http_404_classification():
    """Test that HTTP 404 errors are classified as fail:accession_unresolved."""
    with tempfile.TemporaryDirectory() as tmpdir:
        cache_dir = Path(tmpdir) / "cache"
        cache_dir.mkdir()
        
        # Mock Entrez.efetch to raise HTTP 404
        def mock_efetch_404(*args, **kwargs):
            raise HTTPError("http://test", 404, "Not Found", {}, None)
        
        with patch('cpvis.io.downloader.Entrez.efetch', side_effect=mock_efetch_404):
            result = fetch_genome("INVALID_ACC", cache_dir, force=False)
            
            assert result['success'] is False, "HTTP 404 should result in failure"
            assert "404" in result['note'], f"Error note should mention 404, got: {result['note']}"


def test_success_download_returns_origin():
    """Test that successful downloads return origin='download'."""
    with tempfile.TemporaryDirectory() as tmpdir:
        cache_dir = Path(tmpdir) / "cache"
        cache_dir.mkdir()
        
        # Mock successful download
        mock_handle = MagicMock()
        mock_handle.read.return_value = """LOCUS       NC_000932              154478 bp    DNA     circular PLN
DEFINITION  Test genome
ACCESSION   NC_000932
//
"""
        mock_handle.close.return_value = None
        
        with patch('cpvis.io.downloader.Entrez.efetch', return_value=mock_handle):
            result = fetch_genome("NC_000932", cache_dir, force=False)
            
            assert result['success'] is True, "Download should succeed"
            assert result['origin'] == 'download', f"Origin should be 'download', got: {result.get('origin')}"


def test_cache_hit_returns_origin():
    """Test that cache hits return origin='cache'."""
    with tempfile.TemporaryDirectory() as tmpdir:
        cache_dir = Path(tmpdir) / "cache"
        cache_dir.mkdir()
        
        # Pre-populate cache
        cached_file = cache_dir / "NC_000932.gbk"
        cached_file.write_text("""LOCUS       NC_000932              154478 bp    DNA     circular PLN
DEFINITION  Test genome
ACCESSION   NC_000932
//
""")
        
        # No mocking needed - should hit cache
        result = fetch_genome("NC_000932", cache_dir, force=False)
        
        assert result['success'] is True, "Cache hit should succeed"
        assert result['origin'] == 'cache', f"Origin should be 'cache', got: {result.get('origin')}"


def test_exponential_backoff_on_429():
    """Test that retries occur with exponential backoff on HTTP 429."""
    with tempfile.TemporaryDirectory() as tmpdir:
        cache_dir = Path(tmpdir) / "cache"
        cache_dir.mkdir()
        
        # Track retry attempts
        attempt_count = [0]
        
        def mock_efetch_429_then_success(*args, **kwargs):
            attempt_count[0] += 1
            if attempt_count[0] < 3:
                # Fail first 2 attempts with 429
                raise HTTPError("http://test", 429, "Too Many Requests", {}, None)
            else:
                # Succeed on 3rd attempt
                mock_handle = MagicMock()
                mock_handle.read.return_value = """LOCUS       NC_000932              154478 bp    DNA     circular PLN
DEFINITION  Test genome
ACCESSION   NC_000932
//
"""
                mock_handle.close.return_value = None
                return mock_handle
        
        with patch('cpvis.io.downloader.Entrez.efetch', side_effect=mock_efetch_429_then_success):
            result = fetch_genome("NC_000932", cache_dir, force=False)
            
            assert result['success'] is True, "Should succeed after retries"
            assert attempt_count[0] == 3, f"Should retry 3 times, got {attempt_count[0]}"


def test_max_retries_exhausted():
    """Test that after max retries, download fails with appropriate error."""
    with tempfile.TemporaryDirectory() as tmpdir:
        cache_dir = Path(tmpdir) / "cache"
        cache_dir.mkdir()
        
        # Always return 429
        def mock_efetch_always_429(*args, **kwargs):
            raise HTTPError("http://test", 429, "Too Many Requests", {}, None)
        
        with patch('cpvis.io.downloader.Entrez.efetch', side_effect=mock_efetch_always_429):
            # Patch _MAX_RETRIES to speed up test
            with patch('cpvis.io.downloader._MAX_RETRIES', 2):
                result = fetch_genome("NC_000932", cache_dir, force=False)
                
                assert result['success'] is False, "Should fail after exhausting retries"
                assert "429" in result['note'], f"Error note should mention 429, got: {result['note']}"


if __name__ == "__main__":
    test_http_429_classification()
    print("✓ test_http_429_classification passed")
    
    test_http_404_classification()
    print("✓ test_http_404_classification passed")
    
    test_success_download_returns_origin()
    print("✓ test_success_download_returns_origin passed")
    
    test_cache_hit_returns_origin()
    print("✓ test_cache_hit_returns_origin passed")
    
    test_exponential_backoff_on_429()
    print("✓ test_exponential_backoff_on_429 passed")
    
    test_max_retries_exhausted()
    print("✓ test_max_retries_exhausted passed")
    
    print("\nAll rate limiting tests passed!")
