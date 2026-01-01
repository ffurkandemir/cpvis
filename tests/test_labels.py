"""Tests for label overlap prevention."""

import math
import pytest

from cpvis.layout import CircularLayout, bp_to_angle
from cpvis.model import Feature, FeatureType, Genome, Strand


class TestLabelDeduplication:
    """Test that duplicate labels are properly deduplicated."""
    
    @pytest.fixture
    def genome_with_duplicates(self):
        """Genome with multiple copies of same gene (e.g., IR regions)."""
        return Genome(
            name="TestDupes",
            length=10000,
            features=[
                # Two copies of rrn16 (in IR regions)
                Feature(start=1000, end=1500, strand=Strand.FORWARD,
                       feature_type=FeatureType.RRNA, name="rrn16"),
                Feature(start=8000, end=8500, strand=Strand.FORWARD,
                       feature_type=FeatureType.RRNA, name="rrn16"),
                # Two copies of trnK
                Feature(start=2000, end=2100, strand=Strand.FORWARD,
                       feature_type=FeatureType.TRNA, name="trnK-UUU"),
                Feature(start=7000, end=7100, strand=Strand.FORWARD,
                       feature_type=FeatureType.TRNA, name="trnK-UUU"),
                # Unique gene
                Feature(start=5000, end=5500, strand=Strand.FORWARD,
                       feature_type=FeatureType.CDS, name="rbcL"),
            ]
        )
    
    def test_duplicate_labels_deduplicated(self, genome_with_duplicates):
        """Each gene name should appear only once in labels."""
        layout = CircularLayout(whitelist={"rrn16", "trnK", "rbcL"})
        result = layout.layout(genome_with_duplicates)
        
        label_texts = [l.text for l in result.labels]
        
        # Should have 3 labels, not 5
        assert len(label_texts) == 3
        
        # Check for (×2) suffix on duplicated genes
        assert any("rrn16" in t for t in label_texts)
        assert any("trnK" in t for t in label_texts)
        assert any("rbcL" in t for t in label_texts)
    
    def test_duplicate_count_shown(self, genome_with_duplicates):
        """Duplicated genes should be deduplicated to single clean label."""
        layout = CircularLayout(whitelist={"rrn16", "trnK", "rbcL"})
        result = layout.layout(genome_with_duplicates)
        
        label_texts = [l.text for l in result.labels]
        
        # rrn16 appears twice in genome but should have single clean label
        rrn16_labels = [t for t in label_texts if "rrn16" in t]
        assert len(rrn16_labels) == 1
        # Labels are now clean - no copy count suffix
        assert rrn16_labels[0] == "rrn16"


class TestLabelCollisionResolution:
    """Test that overlapping labels are properly separated."""
    
    @pytest.fixture
    def genome_with_close_genes(self):
        """Genome with genes very close together."""
        return Genome(
            name="TestClose",
            length=10000,
            features=[
                # Three genes in close proximity
                Feature(start=1000, end=1100, strand=Strand.FORWARD,
                       feature_type=FeatureType.CDS, name="psbA"),
                Feature(start=1100, end=1200, strand=Strand.FORWARD,
                       feature_type=FeatureType.CDS, name="psbB"),
                Feature(start=1200, end=1300, strand=Strand.FORWARD,
                       feature_type=FeatureType.CDS, name="psbC"),
                # Distant gene
                Feature(start=5000, end=5500, strand=Strand.FORWARD,
                       feature_type=FeatureType.CDS, name="rbcL"),
            ]
        )
    
    def test_close_labels_separated(self, genome_with_close_genes):
        """Labels for close genes should be pushed apart."""
        layout = CircularLayout(
            canvas_size=800,
            whitelist={"psbA", "psbB", "psbC", "rbcL"}
        )
        result = layout.layout(genome_with_close_genes)
        
        # Get angles for close genes
        angles = {}
        for label in result.labels:
            if label.text in ["psbA", "psbB", "psbC"]:
                angles[label.text] = label.angle
        
        # Should have all three
        assert len(angles) == 3
        
        # Check minimum separation (angles should be spread)
        sorted_angles = sorted(angles.values())
        for i in range(len(sorted_angles) - 1):
            sep = sorted_angles[i + 1] - sorted_angles[i]
            # Should have at least 1 degree separation
            assert sep >= 1.0, f"Labels too close: {sep}° separation"
    
    def test_labels_have_leader_lines(self, genome_with_close_genes):
        """All labels should have leader lines."""
        layout = CircularLayout(whitelist={"psbA", "psbB", "psbC", "rbcL"})
        result = layout.layout(genome_with_close_genes)
        
        # Should have same number of lines as labels
        assert len(result.lines) == len(result.labels)


class TestLabelPriority:
    """Test that high-priority labels are kept when crowded."""
    
    @pytest.fixture
    def crowded_genome(self):
        """Genome with many features in a small area."""
        features = []
        # Many tRNAs clustered together
        for i in range(10):
            features.append(Feature(
                start=1000 + i * 50,
                end=1000 + i * 50 + 70,
                strand=Strand.FORWARD,
                feature_type=FeatureType.TRNA,
                name=f"trn{chr(65 + i)}"
            ))
        # One important rRNA
        features.append(Feature(
            start=1200, end=1400,
            strand=Strand.FORWARD,
            feature_type=FeatureType.RRNA,
            name="rrn16"
        ))
        
        return Genome(name="Crowded", length=10000, features=features)
    
    def test_high_priority_kept(self, crowded_genome):
        """High priority genes (rRNA) should be kept over tRNAs."""
        whitelist = {"rrn16"} | {f"trn{chr(65 + i)}" for i in range(10)}
        layout = CircularLayout(
            canvas_size=800,
            whitelist=whitelist
        )
        result = layout.layout(crowded_genome)
        
        label_texts = [l.text for l in result.labels]
        
        # rrn16 should definitely be present (high priority)
        assert any("rrn16" in t for t in label_texts)


class TestLabelDeterminism:
    """Test that label layout is deterministic."""
    
    def test_same_input_same_labels(self):
        """Same input should produce identical label positions."""
        genome = Genome(
            name="Test",
            length=10000,
            features=[
                Feature(start=1000, end=1500, strand=Strand.FORWARD,
                       feature_type=FeatureType.CDS, name="rbcL"),
                Feature(start=5000, end=5500, strand=Strand.REVERSE,
                       feature_type=FeatureType.CDS, name="matK"),
            ]
        )
        
        layout = CircularLayout(whitelist={"rbcL", "matK"})
        
        result1 = layout.layout(genome)
        result2 = layout.layout(genome)
        
        # Same number of labels
        assert len(result1.labels) == len(result2.labels)
        
        # Same angles
        for l1, l2 in zip(result1.labels, result2.labels):
            assert l1.text == l2.text
            assert abs(l1.angle - l2.angle) < 0.001
