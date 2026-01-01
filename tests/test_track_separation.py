"""Tests for gene track separation and overlap stacking."""

import xml.etree.ElementTree as ET

import pytest

from cpvis.layout import CircularLayout, TrackType
from cpvis.model import Feature, FeatureType, Genome, Strand
from cpvis.render_svg import render_svg


class TestTrackSeparation:
    """Test visual separation between forward and reverse tracks."""
    
    def test_track_gap_sufficient(self):
        """Gap between forward and reverse tracks should be adequate."""
        genome = Genome(
            name="TestGap",
            length=5000,
            features=[
                Feature(start=1000, end=1500, strand=Strand.FORWARD,
                       feature_type=FeatureType.CDS, name="forward_gene"),
                Feature(start=3000, end=3500, strand=Strand.REVERSE,
                       feature_type=FeatureType.CDS, name="reverse_gene"),
            ]
        )
        
        layout = CircularLayout()
        result = layout.layout(genome)
        
        # Get track configs
        outer_track = layout._get_track(TrackType.GENE_OUTER)
        inner_track = layout._get_track(TrackType.GENE_INNER)
        
        assert outer_track is not None
        assert inner_track is not None
        
        # Check gap between tracks (inner radius of outer - outer radius of inner)
        gap = outer_track.inner_radius - inner_track.outer_radius
        
        # Should have at least 4% gap for clear separation
        assert gap >= 0.04, f"Gap too small: {gap:.3f}, expected >= 0.04"
    
    def test_features_in_correct_tracks(self):
        """Forward features should be outer, reverse features inner."""
        genome = Genome(
            name="TestCorrect",
            length=10000,
            features=[
                Feature(start=1000, end=2000, strand=Strand.FORWARD,
                       feature_type=FeatureType.CDS, name="fwd"),
                Feature(start=5000, end=6000, strand=Strand.REVERSE,
                       feature_type=FeatureType.CDS, name="rev"),
            ]
        )
        
        layout = CircularLayout()
        result = layout.layout(genome)
        
        # Find arcs for each feature
        forward_arcs = [arc for arc in result.arcs if arc.strand == Strand.FORWARD]
        reverse_arcs = [arc for arc in result.arcs if arc.strand == Strand.REVERSE]
        
        assert len(forward_arcs) > 0
        assert len(reverse_arcs) > 0
        
        # Forward arcs should have larger radius than reverse
        fwd_radius = (forward_arcs[0].inner_radius + forward_arcs[0].outer_radius) / 2
        rev_radius = (reverse_arcs[0].inner_radius + reverse_arcs[0].outer_radius) / 2
        
        assert fwd_radius > rev_radius, "Forward track should be outside reverse track"


class TestOverlapStacking:
    """Test overlap detection and lane stacking."""
    
    @pytest.fixture
    def overlapping_genome(self):
        """Genome with overlapping features on same strand."""
        return Genome(
            name="TestOverlap",
            length=5000,
            features=[
                # Three overlapping forward features
                Feature(start=1000, end=1500, strand=Strand.FORWARD,
                       feature_type=FeatureType.CDS, name="gene1"),
                Feature(start=1200, end=1700, strand=Strand.FORWARD,
                       feature_type=FeatureType.CDS, name="gene2"),
                Feature(start=1400, end=1900, strand=Strand.FORWARD,
                       feature_type=FeatureType.CDS, name="gene3"),
            ]
        )
    
    def test_overlaps_detected(self, overlapping_genome):
        """Overlap detection should assign features to different lanes."""
        layout = CircularLayout()
        lane_assignments = layout._detect_overlaps(
            overlapping_genome.features, 
            overlapping_genome.length
        )
        
        # Should have lane assignments for all features
        assert len(lane_assignments) == 3
        
        # At least two features should be in different lanes
        lanes = set(lane_assignments.values())
        assert len(lanes) >= 2, "Overlapping features should use multiple lanes"
    
    def test_overlapping_features_stacked(self, overlapping_genome):
        """Overlapping features should have different radii."""
        layout = CircularLayout()
        result = layout.layout(overlapping_genome)
        
        # Get arcs for the three overlapping features
        arcs = [arc for arc in result.arcs if arc.strand == Strand.FORWARD]
        assert len(arcs) == 3
        
        # Check if they have different inner radii (indicating stacking)
        radii = set(arc.inner_radius for arc in arcs)
        assert len(radii) >= 2, "Overlapping features should be stacked at different radii"
    
    def test_non_overlapping_same_lane(self):
        """Non-overlapping features should use lane 0."""
        genome = Genome(
            name="TestNonOverlap",
            length=10000,
            features=[
                Feature(start=1000, end=1500, strand=Strand.FORWARD,
                       feature_type=FeatureType.CDS, name="gene1"),
                Feature(start=3000, end=3500, strand=Strand.FORWARD,
                       feature_type=FeatureType.CDS, name="gene2"),
                Feature(start=5000, end=5500, strand=Strand.FORWARD,
                       feature_type=FeatureType.CDS, name="gene3"),
            ]
        )
        
        layout = CircularLayout()
        lane_assignments = layout._detect_overlaps(genome.features, genome.length)
        
        # All should be in lane 0 since they don't overlap
        assert all(lane == 0 for lane in lane_assignments.values())


class TestSVGRendering:
    """Test track separation in rendered SVG."""
    
    def test_svg_renders_with_stacking(self):
        """SVG should render successfully with lane stacking."""
        genome = Genome(
            name="TestSVG",
            length=10000,
            features=[
                Feature(start=1000, end=2000, strand=Strand.FORWARD,
                       feature_type=FeatureType.CDS, name="fwd1"),
                Feature(start=1500, end=2500, strand=Strand.FORWARD,
                       feature_type=FeatureType.CDS, name="fwd2"),
                Feature(start=5000, end=6000, strand=Strand.REVERSE,
                       feature_type=FeatureType.CDS, name="rev1"),
            ]
        )
        
        layout = CircularLayout()
        result = layout.layout(genome)
        svg_content = render_svg(result)
        
        # Should parse successfully
        root = ET.fromstring(svg_content)
        
        # Check for feature group
        feature_groups = root.findall('.//{http://www.w3.org/2000/svg}g[@id="features"]')
        assert len(feature_groups) >= 1
        
        # Should have paths for all features
        paths = root.findall('.//{http://www.w3.org/2000/svg}path')
        assert len(paths) >= 3, "Should have paths for all features"
