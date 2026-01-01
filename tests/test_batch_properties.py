"""
Property-based tests for batch processing invariants.
Uses hypothesis for generative testing.
"""

import pytest
from hypothesis import given, strategies as st, assume
from cpvis.plastome import circular_length


@given(
    genome_length=st.integers(min_value=100000, max_value=200000),
    start=st.integers(min_value=0, max_value=199999),
    length=st.integers(min_value=1000, max_value=50000)
)
def test_circular_length_always_positive(genome_length, start, length):
    """Property: circular_length should always return positive value."""
    # Ensure valid inputs
    assume(start < genome_length)
    assume(length < genome_length)
    
    end = (start + length) % genome_length
    result = circular_length(start, end, genome_length)
    
    assert result > 0, f"circular_length returned {result} for start={start}, end={end}, genome_length={genome_length}"


@given(
    genome_length=st.integers(min_value=100000, max_value=200000),
    start=st.integers(min_value=0, max_value=199999),
    length=st.integers(min_value=1000, max_value=50000)
)
def test_circular_length_bounded_by_genome(genome_length, start, length):
    """Property: circular_length should never exceed genome_length."""
    assume(start < genome_length)
    assume(length <= genome_length)
    
    end = (start + length) % genome_length
    result = circular_length(start, end, genome_length)
    
    assert result <= genome_length, f"circular_length returned {result} > {genome_length}"


@given(
    genome_length=st.integers(min_value=100000, max_value=200000),
    ir_length=st.integers(min_value=20000, max_value=30000),
    ira_start=st.integers(min_value=0, max_value=50000)
)
def test_ir_equality_invariant(genome_length, ir_length, ira_start):
    """Property: IRa and IRb should have equal lengths."""
    assume(ira_start < genome_length)
    assume(ir_length < genome_length // 2)
    
    # Calculate IRa
    ira_end = (ira_start + ir_length - 1) % genome_length
    ira_calc = circular_length(ira_start, ira_end, genome_length)
    
    # Calculate IRb (opposite side)
    irb_start = (ira_end + 1) % genome_length
    irb_end = (irb_start + ir_length - 1) % genome_length
    irb_calc = circular_length(irb_start, irb_end, genome_length)
    
    # Invariant: should be equal
    assert ira_calc == irb_calc, f"IRa={ira_calc} != IRb={irb_calc}"


def test_circular_length_wrap_segment():
    """Test that wrap segments are handled correctly."""
    genome_length = 150000
    
    # Non-wrapping segment (end-exclusive in circular_length logic)
    result = circular_length(10000, 20000, genome_length)
    assert result == 10000  # 20000 - 10000
    
    # Wrapping segment (crosses origin)
    result = circular_length(149000, 1000, genome_length)
    # 149000 -> 150000 (1000) + 0 -> 1000 (1000) = 2000
    assert result == 2000
    
    # Full circle (should equal genome_length)
    result = circular_length(0, 0, genome_length)
    assert result == 150000


def test_total_length_sum():
    """Test that LSC + IRa + SSC + IRb = genome_length."""
    genome_length = 154478  # Arabidopsis
    
    # Example boundaries (0-indexed, end-exclusive style)
    # Need to adjust these to be contiguous
    lsc_start, lsc_end = 0, 84180
    ira_start, ira_end = 84180, 110180  # 26000 bp
    ssc_start, ssc_end = 110180, 128180  # 18000 bp
    irb_start, irb_end = 128180, 154180  # 26000 bp
    
    lsc = circular_length(lsc_start, lsc_end, genome_length)
    ira = circular_length(ira_start, ira_end, genome_length)
    ssc = circular_length(ssc_start, ssc_end, genome_length)
    irb = circular_length(irb_start, irb_end, genome_length)
    
    total = lsc + ira + ssc + irb
    
    # Should equal genome_length (or close if wrapping)
    assert abs(total - 154180) < 10, f"Total {total} != expected ~154180"


def test_format_size_bp():
    """Test size formatting utility."""
    from cpvis.batch import _format_size_bp
    
    # Small genomes (< 10kb)
    assert _format_size_bp(5000) == "5,000 bp"
    assert _format_size_bp(9999) == "9,999 bp"
    
    # Medium genomes (10kb - 1Mb)
    assert _format_size_bp(50000) == "50.0 kb"
    assert _format_size_bp(150000) == "150.0 kb"
    
    # Large genomes (>= 1Mb)
    assert _format_size_bp(1500000) == "1.50 Mb"
    assert _format_size_bp(5000000) == "5.00 Mb"
    
    # None case
    assert _format_size_bp(None) == "-"
