"""
Tests for rendering quality gates.

Validates rendering invariants without brittle pixel comparisons.
"""

import xml.etree.ElementTree as ET
from pathlib import Path

import pytest

from cpvis.layout import CircularLayout
from cpvis.model import Feature, FeatureType, Genome, Strand
from cpvis.render_svg import render_svg


class TestLabelInvariants:
    """Test label rendering invariants (Part 6)."""
    
    def test_no_empty_labels_when_enabled(self):
        """Labels should not be empty strings."""
        genome = Genome(
            name="TestLabels",
            length=10000,
            features=[
                Feature(start=1000, end=1500, strand=Strand.FORWARD,
                       feature_type=FeatureType.CDS, name="rbcL"),
                Feature(start=3000, end=3500, strand=Strand.FORWARD,
                       feature_type=FeatureType.CDS, name="matK"),
            ]
        )
        
        layout = CircularLayout(whitelist={"rbcL", "matK"})
        result = layout.layout(genome)
        
        # All labels should have non-empty text
        for label in result.labels:
            assert label.text and len(label.text.strip()) > 0, \
                "Label text must not be empty"
    
    def test_label_collision_non_overlapping(self):
        """Dense labels should not overlap after collision resolution."""
        genome = Genome(
            name="DenseTest",
            length=10000,
            features=[
                Feature(start=1000 + i*100, end=1000 + i*100 + 50,
                       strand=Strand.FORWARD, feature_type=FeatureType.CDS,
                       name=f"gene{i}")
                for i in range(10)
            ]
        )
        
        whitelist = {f"gene{i}" for i in range(10)}
        layout = CircularLayout(whitelist=whitelist)
        result = layout.layout(genome)
        
        # Check angular separation
        angles = sorted([l.angle for l in result.labels])
        if len(angles) > 1:
            min_sep = min(angles[i+1] - angles[i] for i in range(len(angles)-1))
            # Should maintain some minimum separation
            assert min_sep >= 0.5, f"Labels too close: {min_sep}° separation"


class TestGCTrackBounds:
    """Test GC content track confinement (Part 6)."""
    
    def test_gc_track_confined_to_ring(self):
        """GC track should stay within its designated ring."""
        genome = Genome(
            name="TestGC",
            length=50000,
            sequence="ATCG" * 12500,  # Simple sequence
            features=[]
        )
        
        layout = CircularLayout()
        result = layout.layout(genome, show_gc=True)
        
        # GC track exists
        assert result.gc_path is not None
        
        # Track should be confined to 0.50-0.70 radius range
        # This is validated structurally - the path uses those radii
        from cpvis.layout import TrackType
        gc_track = layout._get_track(TrackType.GC)
        assert gc_track is not None
        assert gc_track.inner_radius >= 0.48  # Small tolerance
        assert gc_track.outer_radius <= 0.72


class TestSVGStructure:
    """Test SVG structure and layer presence (Part 6)."""
    
    def test_svg_has_expected_groups(self):
        """SVG should contain expected layer groups."""
        genome = Genome(
            name="StructureTest",
            length=10000,
            features=[
                Feature(start=1000, end=1500, strand=Strand.FORWARD,
                       feature_type=FeatureType.CDS, name="testGene"),
            ]
        )
        
        layout = CircularLayout(whitelist={"testGene"})
        result = layout.layout(genome, show_gc=True)
        
        # Render to string
        svg_str = render_svg(result, title="Test", length=genome.length, show_legend=True)
        
        # Parse SVG
        root = ET.fromstring(svg_str)
        
        # Find groups
        groups = root.findall('.//{http://www.w3.org/2000/svg}g')
        group_ids = [g.get('id') for g in groups if g.get('id')]
        
        # Expected layers
        assert 'features' in group_ids, "Features layer missing"
        assert 'labels' in group_ids, "Labels layer missing"
        assert 'legend' in group_ids, "Legend layer missing"
    
    def test_svg_deterministic_element_count(self):
        """Same genome should produce same number of SVG elements."""
        genome = Genome(
            name="DeterminismTest",
            length=5000,
            features=[
                Feature(start=1000, end=1500, strand=Strand.FORWARD,
                       feature_type=FeatureType.CDS, name="geneA"),
                Feature(start=3000, end=3500, strand=Strand.REVERSE,
                       feature_type=FeatureType.CDS, name="geneB"),
            ]
        )
        
        layout1 = CircularLayout(whitelist={"geneA", "geneB"})
        result1 = layout1.layout(genome, show_gc=False)
        svg1 = render_svg(result1, title="Test1", length=genome.length)
        
        layout2 = CircularLayout(whitelist={"geneA", "geneB"})
        result2 = layout2.layout(genome, show_gc=False)
        svg2 = render_svg(result2, title="Test1", length=genome.length)
        
        # SVG should be identical
        assert svg1 == svg2, "Rendering is not deterministic"


class TestLanguageGate:
    """Ensure repository contains only English content (Part 6)."""
    
    def test_no_turkish_in_code(self):
        """Code files should not contain Turkish characters."""
        # Simple heuristic: check for Turkish-specific letters
        turkish_chars = set("ğĞıİöÖüÜşŞçÇ")
        
        repo_root = Path(__file__).parent.parent
        code_files = list(repo_root.glob("**/*.py"))
        
        violations = []
        for file_path in code_files:
            if "venv" in str(file_path) or ".git" in str(file_path):
                continue
            
            try:
                content = file_path.read_text(encoding="utf-8")
                if any(char in content for char in turkish_chars):
                    violations.append(str(file_path.relative_to(repo_root)))
            except Exception:
                pass  # Skip files that can't be read
        
        assert not violations, f"Turkish characters found in: {violations}"
    
    def test_no_turkish_in_docs(self):
        """Documentation should not contain Turkish characters."""
        turkish_chars = set("ğĞıİöÖüÜşŞçÇ")
        
        repo_root = Path(__file__).parent.parent
        doc_files = list(repo_root.glob("**/*.md"))
        
        violations = []
        for file_path in doc_files:
            if ".git" in str(file_path):
                continue
            
            try:
                content = file_path.read_text(encoding="utf-8")
                if any(char in content for char in turkish_chars):
                    violations.append(str(file_path.relative_to(repo_root)))
            except Exception:
                pass
        
        assert not violations, f"Turkish characters found in: {violations}"
