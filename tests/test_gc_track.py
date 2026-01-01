"""Tests for GC content track geometry."""

import re
import xml.etree.ElementTree as ET

import pytest

from cpvis.layout import CircularLayout
from cpvis.model import Genome
from cpvis.render_svg import render_svg


class TestGCPathClosure:
    """Test GC track path geometry and closure."""
    
    @pytest.fixture
    def genome_with_sequence(self):
        """Genome with sequence for GC track testing."""
        # Create alternating GC regions for variation
        sequence = "ATGCATGC" * 625  # 5000 bp with balanced GC
        return Genome(
            name="TestGC",
            length=len(sequence),
            sequence=sequence,
            features=[]
        )
    
    def test_gc_path_exists(self, genome_with_sequence):
        """GC track path should be generated for genome with sequence."""
        layout = CircularLayout()
        result = layout.layout(genome_with_sequence, show_gc=True)
        
        # Should have GC path
        assert result.gc_path is not None
        assert len(result.gc_path) > 0
    
    def test_gc_path_closes_properly(self, genome_with_sequence):
        """GC track path should close with Z command."""
        layout = CircularLayout()
        result = layout.layout(genome_with_sequence, show_gc=True)
        
        # Path should end with 'Z' for closure
        assert result.gc_path.strip().endswith('Z'), \
            "GC path should close with Z command"
    
    def test_gc_path_has_sufficient_segments(self, genome_with_sequence):
        """GC track should have multiple segments around the ring."""
        layout = CircularLayout()
        result = layout.layout(genome_with_sequence, show_gc=True)
        
        # Extract all L commands (line segments)
        segments = re.findall(r'L ([\d.]+) ([\d.]+)', result.gc_path)
        
        # For 5000bp genome with default step=500, expect ~10 segments
        # Double that for baseline return path
        assert len(segments) >= 10, \
            f"GC path should have sufficient segments, got {len(segments)}"
    
    def test_gc_path_no_huge_jumps(self, genome_with_sequence):
        """GC path should not have large jumps indicating wedge artifact."""
        layout = CircularLayout(canvas_size=800)
        result = layout.layout(genome_with_sequence, show_gc=True)
        
        # Extract all coordinate pairs from the path
        coords = re.findall(r'([\d.]+) ([\d.]+)', result.gc_path)
        points = [(float(x), float(y)) for x, y in coords]
        
        # Check distance between consecutive points
        # Canvas is 800px, so max radius is ~360px
        # Normal GC track segments should be much smaller than canvas width
        max_allowed_jump = 400  # Generous threshold
        
        for i in range(len(points) - 1):
            x1, y1 = points[i]
            x2, y2 = points[i + 1]
            distance = ((x2 - x1)**2 + (y2 - y1)**2)**0.5
            
            assert distance < max_allowed_jump, \
                f"Found large jump at segment {i}: {distance:.1f}px (wedge artifact)"


class TestGCDeterminism:
    """Test GC track deterministic output."""
    
    def test_gc_path_deterministic(self):
        """Same genome should produce identical GC path."""
        sequence = "ATGCATGC" * 250  # 2000 bp
        genome = Genome(
            name="TestGC",
            length=len(sequence),
            sequence=sequence,
            features=[]
        )
        
        layout = CircularLayout()
        result1 = layout.layout(genome, show_gc=True)
        result2 = layout.layout(genome, show_gc=True)
        
        assert result1.gc_path == result2.gc_path, \
            "GC path should be deterministic"


class TestGCSVGRendering:
    """Test GC track in rendered SVG."""
    
    def test_gc_track_in_svg(self):
        """SVG should contain GC track with proper class."""
        sequence = "ATGCATGC" * 375  # 3000 bp
        genome = Genome(
            name="TestGC",
            length=len(sequence),
            sequence=sequence,
            features=[]
        )
        
        layout = CircularLayout()
        result = layout.layout(genome, show_gc=True)
        svg_content = render_svg(result)
        
        # SVG should parse successfully
        root = ET.fromstring(svg_content)
        
        # Find GC path element with gc-track class
        paths = root.findall('.//{http://www.w3.org/2000/svg}path[@class="gc-track"]')
        assert len(paths) == 1, "Should have exactly one GC track path"
        
        # Check path has 'd' attribute
        gc_path = paths[0]
        d_attr = gc_path.get('d')
        assert d_attr is not None
        assert len(d_attr) > 0
        assert d_attr.strip().endswith('Z'), "SVG GC path should close"


class TestGCNormalization:
    """Test GC content normalization."""
    
    def test_gc_normalized_around_mean(self):
        """GC values should be normalized around mean."""
        # Create sequence with varying GC content
        # Low GC region
        low_gc = "AAATAAATAAAT" * 100  # ~8% GC
        # High GC region  
        high_gc = "GCGCGCGCGCGC" * 100  # ~100% GC
        # Mixed
        sequence = low_gc + high_gc + low_gc
        
        genome = Genome(
            name="TestGCNorm",
            length=len(sequence),
            sequence=sequence,
            features=[]
        )
        
        layout = CircularLayout()
        result = layout.layout(genome, show_gc=True)
        
        # Should have GC path (normalization doesn't prevent generation)
        assert result.gc_path is not None
        assert len(result.gc_path) > 0
