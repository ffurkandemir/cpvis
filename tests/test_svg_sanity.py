"""Tests for SVG sanity - regression tests for geometry bugs."""

import re
import pytest
from pathlib import Path

from cpvis.layout import CircularLayout
from cpvis.model import Feature, FeatureType, Genome, Region, RegionType, Strand
from cpvis.render_svg import render_svg


class TestSVGSanity:
    """Regression tests to prevent giant arcs and other geometry issues."""
    
    @pytest.fixture
    def genome_with_oversized_regions(self):
        """
        Genome where region coordinates exceed genome length.
        This was causing giant arc artifacts.
        """
        return Genome(
            name="TestOversized",
            length=300,  # Small genome
            features=[
                Feature(start=99, end=600, strand=Strand.FORWARD,
                       feature_type=FeatureType.CDS, name="geneA"),
            ],
            regions=[
                # Regions with coords > genome length (like sample.gbk)
                Region(RegionType.LSC, 0, 1300),
                Region(RegionType.IRA, 1299, 2000),
                Region(RegionType.SSC, 1999, 3000),
                Region(RegionType.IRB, 2999, 5000),
            ]
        )
    
    @pytest.fixture  
    def normal_genome(self):
        """Normal genome with proper coordinates."""
        return Genome(
            name="TestNormal",
            length=10000,
            features=[
                Feature(start=100, end=500, strand=Strand.FORWARD,
                       feature_type=FeatureType.CDS, name="gene1"),
                Feature(start=5000, end=5500, strand=Strand.REVERSE,
                       feature_type=FeatureType.CDS, name="gene2"),
            ],
            regions=[
                Region(RegionType.LSC, 0, 4000),
                Region(RegionType.IRA, 4000, 6000),
                Region(RegionType.SSC, 6000, 8000),
                Region(RegionType.IRB, 8000, 10000),
            ]
        )
    
    def test_no_giant_circles(self, genome_with_oversized_regions):
        """
        Circles should have reasonable radii.
        r should be <= canvas/2 - padding with some tolerance.
        """
        layout = CircularLayout(canvas_size=800, padding=80)
        result = layout.layout(genome_with_oversized_regions)
        svg = render_svg(result)
        
        # Find all circle elements and check radii
        circle_pattern = r'<circle[^>]*r="([0-9.]+)"'
        circles = re.findall(circle_pattern, svg)
        
        max_allowed_radius = 800 / 2 + 50  # canvas/2 + tolerance
        
        for r_str in circles:
            r = float(r_str)
            assert r <= max_allowed_radius, f"Circle radius {r} exceeds max {max_allowed_radius}"
    
    def test_no_extreme_path_coordinates(self, genome_with_oversized_regions):
        """
        All path coordinates should be within reasonable bounds.
        No coordinates should be wildly outside the canvas.
        """
        layout = CircularLayout(canvas_size=800, padding=80)
        result = layout.layout(genome_with_oversized_regions)
        svg = render_svg(result)
        
        # Find all numeric coordinates in path d attributes
        # Match numbers in format like "400.00" or "-123.45"
        coord_pattern = r'[-]?[0-9]+\.?[0-9]*'
        
        # Extract path d attributes
        path_pattern = r'd="([^"]+)"'
        paths = re.findall(path_pattern, svg)
        
        max_coord = 800 * 2  # Allow 2x canvas as reasonable bound
        
        for path_d in paths:
            coords = re.findall(coord_pattern, path_d)
            for coord_str in coords:
                coord = float(coord_str)
                assert abs(coord) <= max_coord, \
                    f"Path coordinate {coord} exceeds bounds ±{max_coord}"
    
    def test_arc_large_flag_sanity(self, genome_with_oversized_regions):
        """
        Arc commands should have consistent large-arc-flag values.
        The pattern 'A rx ry rotation large-arc-flag sweep x y' 
        large-arc-flag should be 0 or 1.
        """
        layout = CircularLayout(canvas_size=800, padding=80)
        result = layout.layout(genome_with_oversized_regions)
        svg = render_svg(result)
        
        # Pattern for SVG arc command: A rx ry x-axis-rotation large-arc-flag sweep-flag x y
        arc_pattern = r'A\s+([0-9.]+)\s+([0-9.]+)\s+[0-9.]+\s+([01])\s+([01])'
        arcs = re.findall(arc_pattern, svg)
        
        for rx, ry, large_arc, sweep in arcs:
            # Radii should be reasonable
            assert float(rx) <= 400, f"Arc rx {rx} too large"
            assert float(ry) <= 400, f"Arc ry {ry} too large"
            # Flags should be 0 or 1 (regex already ensures this)
            assert large_arc in ('0', '1')
            assert sweep in ('0', '1')
    
    def test_normal_genome_renders_correctly(self, normal_genome):
        """Normal genome should render without issues."""
        layout = CircularLayout(canvas_size=800, padding=80)
        result = layout.layout(normal_genome)
        svg = render_svg(result)
        
        # Should contain expected elements
        assert '<svg' in svg
        assert '</svg>' in svg
        assert 'id="quadripartite-regions"' in svg
        assert 'id="features"' in svg
    
    def test_deterministic_output(self, genome_with_oversized_regions):
        """Same input should produce identical SVG output."""
        layout = CircularLayout(canvas_size=800, padding=80)
        
        result1 = layout.layout(genome_with_oversized_regions)
        svg1 = render_svg(result1, title="Test")
        
        result2 = layout.layout(genome_with_oversized_regions)
        svg2 = render_svg(result2, title="Test")
        
        assert svg1 == svg2, "SVG output should be deterministic"
