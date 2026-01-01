"""Tests for circular layout engine."""

import pytest
import math

from cpvis.layout import (
    bp_to_angle,
    angle_to_xy,
    CircularLayout,
    DEFAULT_WHITELIST,
)
from cpvis.model import Feature, FeatureType, Genome, Strand


class TestCoordinateConversion:
    def test_bp_to_angle_start(self):
        # Position 0 should be at angle 0
        assert bp_to_angle(0, 1000) == 0.0
    
    def test_bp_to_angle_quarter(self):
        # 25% of genome should be at 90 degrees
        angle = bp_to_angle(250, 1000)
        assert abs(angle - 90.0) < 0.01
    
    def test_bp_to_angle_half(self):
        # Middle of genome should be at 180 degrees
        angle = bp_to_angle(500, 1000)
        assert abs(angle - 180.0) < 0.01
    
    def test_bp_to_angle_end(self):
        # End of genome should be at 360 degrees
        angle = bp_to_angle(1000, 1000)
        assert abs(angle - 360.0) < 0.01
    
    def test_angle_to_xy_top(self):
        # Angle 0 (top) should give x=center, y=center-radius
        x, y = angle_to_xy(0, 100, 200, 200)
        assert abs(x - 200) < 0.01
        assert abs(y - 100) < 0.01
    
    def test_angle_to_xy_right(self):
        # Angle 90 (right) should give x=center+radius, y=center
        x, y = angle_to_xy(90, 100, 200, 200)
        assert abs(x - 300) < 0.01
        assert abs(y - 200) < 0.01
    
    def test_angle_to_xy_bottom(self):
        # Angle 180 (bottom) should give x=center, y=center+radius
        x, y = angle_to_xy(180, 100, 200, 200)
        assert abs(x - 200) < 0.01
        assert abs(y - 300) < 0.01


class TestCircularLayout:
    @pytest.fixture
    def simple_genome(self):
        return Genome(
            name="Test",
            length=10000,
            features=[
                Feature(
                    start=100, end=500, strand=Strand.FORWARD,
                    feature_type=FeatureType.CDS, name="rbcL"
                ),
                Feature(
                    start=1000, end=1500, strand=Strand.REVERSE,
                    feature_type=FeatureType.CDS, name="matK"
                ),
                Feature(
                    start=2000, end=2100, strand=Strand.FORWARD,
                    feature_type=FeatureType.TRNA, name="trnH-GUG"
                ),
            ]
        )
    
    def test_layout_creates_arcs(self, simple_genome):
        layout = CircularLayout()
        result = layout.layout(simple_genome)
        
        # Should have arcs for features
        assert len(result.arcs) >= 3
    
    def test_layout_dimensions(self, simple_genome):
        layout = CircularLayout(canvas_size=1000)
        result = layout.layout(simple_genome)
        
        assert result.width == 1000
        assert result.height == 1000
        assert result.center_x == 500
        assert result.center_y == 500
    
    def test_whitelist_filtering(self, simple_genome):
        # Only label rbcL
        layout = CircularLayout(whitelist={"rbcL"})
        result = layout.layout(simple_genome)
        
        # Should have exactly one label
        label_names = [l.text for l in result.labels]
        assert "rbcL" in label_names
        assert len([l for l in label_names if l == "rbcL"]) == 1
    
    def test_default_whitelist_coverage(self):
        # Ensure default whitelist has common genes
        assert "rbcL" in DEFAULT_WHITELIST
        assert "psbA" in DEFAULT_WHITELIST
        assert "matK" in DEFAULT_WHITELIST
        assert "rrn16" in DEFAULT_WHITELIST


class TestDeterminism:
    def test_same_input_same_output(self):
        """Verify deterministic output - same input produces same layout."""
        genome = Genome(
            name="Test",
            length=10000,
            features=[
                Feature(start=100, end=500, strand=Strand.FORWARD,
                       feature_type=FeatureType.CDS, name="gene1"),
                Feature(start=1000, end=1500, strand=Strand.REVERSE,
                       feature_type=FeatureType.CDS, name="gene2"),
            ]
        )
        
        layout = CircularLayout(canvas_size=800)
        
        result1 = layout.layout(genome)
        result2 = layout.layout(genome)
        
        # Compare arc positions
        assert len(result1.arcs) == len(result2.arcs)
        for a1, a2 in zip(result1.arcs, result2.arcs):
            assert a1.start_angle == a2.start_angle
            assert a1.end_angle == a2.end_angle
