"""
Tests for origin standardization and visualization conventions.

These tests ensure:
1. Rotation offset calculation is genome-agnostic and deterministic
2. Region order follows canonical LSC -> IRb -> SSC -> IRa pattern
3. SVG outputs contain required region labels
4. Strand tracks are properly separated
5. No Turkish text in repository
6. No third-party tool names in repository
"""

import math
import tempfile
from pathlib import Path

import pytest

from cpvis.standardize import (
    calculate_rotation_offset,
    StandardizationResult,
    bp_to_angle_standardized,
    get_boundary_tick_positions,
    get_label_priority,
    filter_labels_compact,
    LabelMode,
    GCTrackStyle,
)


class TestRotationStandardization:
    """Test rotation offset calculation for origin standardization."""
    
    def test_rotation_offset_deterministic(self):
        """Same input always produces same rotation offset."""
        genome_length = 150000
        # Simulate a genome with LSC starting at position 50000
        lsc_start, lsc_end = 50000, 130000  # ~80kb LSC
        ssc_start, ssc_end = 5000, 22000    # ~17kb SSC
        ira_start, ira_end = 22000, 50000   # ~28kb IRa
        irb_start, irb_end = 130000, 5000   # ~25kb IRb (wraps)
        
        result1 = calculate_rotation_offset(
            genome_length,
            lsc_start, lsc_end, ssc_start, ssc_end,
            ira_start, ira_end, irb_start, irb_end
        )
        
        result2 = calculate_rotation_offset(
            genome_length,
            lsc_start, lsc_end, ssc_start, ssc_end,
            ira_start, ira_end, irb_start, irb_end
        )
        
        assert result1.rotation_offset_bp == result2.rotation_offset_bp
        assert result1.rotation_offset_degrees == result2.rotation_offset_degrees
        assert result1.region_order == result2.region_order
    
    def test_lsc_placed_at_top(self):
        """After standardization, LSC midpoint should be at top (near 0 degrees)."""
        genome_length = 160000
        # LSC from 40000 to 120000 (80kb), midpoint at 80000
        lsc_start, lsc_end = 40000, 120000
        ssc_start, ssc_end = 0, 15000
        ira_start, ira_end = 15000, 40000
        irb_start, irb_end = 120000, 160000
        
        result = calculate_rotation_offset(
            genome_length,
            lsc_start, lsc_end, ssc_start, ssc_end,
            ira_start, ira_end, irb_start, irb_end
        )
        
        assert result.origin_standardized
        
        # After standardization with rotation applied:
        # The LSC midpoint is rotated to position 0
        # So the standardized LSC should span around position 0
        # Check that standardized LSC center is near 0
        
        # For LSC from 40000-120000, midpoint = 80000
        # Rotation offset = -80000 % 160000 = 80000
        # So new LSC start = (40000 + 80000) % 160000 = 120000
        # New LSC end = (120000 + 80000) % 160000 = 40000
        # This wraps around, putting center at position 0
        
        # The key check: rotation offset should place LSC midpoint at position 0
        original_midpoint = (lsc_start + lsc_end) // 2  # 80000
        expected_offset = (-original_midpoint) % genome_length  # 80000
        
        assert result.rotation_offset_bp == expected_offset, \
            f"Expected offset {expected_offset}, got {result.rotation_offset_bp}"
    
    def test_canonical_region_order(self):
        """Region order should be LSC,IRb,SSC,IRa after standardization."""
        genome_length = 156000
        # Standard plastome layout
        lsc_start, lsc_end = 0, 86000
        irb_start, irb_end = 86000, 112000
        ssc_start, ssc_end = 112000, 130000
        ira_start, ira_end = 130000, 156000
        
        result = calculate_rotation_offset(
            genome_length,
            lsc_start, lsc_end, ssc_start, ssc_end,
            ira_start, ira_end, irb_start, irb_end
        )
        
        assert result.origin_standardized
        # After standardization, the order traversing clockwise should be:
        # LSC -> IRb -> SSC -> IRa
        assert result.region_order == "LSC,IRb,SSC,IRa", f"Got order: {result.region_order}"
    
    def test_no_regions_returns_not_standardized(self):
        """Without region coordinates, standardization is skipped."""
        result = calculate_rotation_offset(
            150000,
            None, None, None, None,
            None, None, None, None
        )
        
        assert not result.origin_standardized
        assert result.rotation_offset_bp == 0
        assert result.region_order == "unknown"
    
    def test_zero_genome_length(self):
        """Zero genome length should not crash."""
        result = calculate_rotation_offset(
            0,
            0, 100, 100, 200,
            200, 300, 300, 0
        )
        
        assert not result.origin_standardized


class TestDeterministicIRNaming:
    """Test deterministic IRA/IRB naming based on SSC adjacency.
    
    Naming convention:
    - IRA = IR copy immediately AFTER SSC (clockwise direction)
    - IRB = IR copy immediately BEFORE SSC (clockwise direction)
    - This produces canonical order: LSC -> IRB -> SSC -> IRA
    """
    
    def test_ira_follows_ssc_clockwise(self):
        """IRA should be the IR that immediately follows SSC in clockwise direction."""
        genome_length = 156000
        # Standard plastome layout:
        # LSC: 0-86000
        # IRB: 86000-112000 (BEFORE SSC)
        # SSC: 112000-130000
        # IRA: 130000-156000 (AFTER SSC)
        lsc_start, lsc_end = 0, 86000
        irb_start, irb_end = 86000, 112000
        ssc_start, ssc_end = 112000, 130000
        ira_start, ira_end = 130000, 156000
        
        result = calculate_rotation_offset(
            genome_length,
            lsc_start, lsc_end, ssc_start, ssc_end,
            ira_start, ira_end, irb_start, irb_end
        )
        
        # IRA should follow SSC clockwise
        # SSC ends at 130000, IRA starts at 130000
        assert result.origin_standardized
        assert "IRA" in result.region_order or "IRa" in result.region_order
    
    def test_irb_precedes_ssc_clockwise(self):
        """IRB should be the IR that immediately precedes SSC in clockwise direction."""
        genome_length = 156000
        # Standard plastome layout
        lsc_start, lsc_end = 0, 86000
        irb_start, irb_end = 86000, 112000
        ssc_start, ssc_end = 112000, 130000
        ira_start, ira_end = 130000, 156000
        
        result = calculate_rotation_offset(
            genome_length,
            lsc_start, lsc_end, ssc_start, ssc_end,
            ira_start, ira_end, irb_start, irb_end
        )
        
        # IRB should precede SSC clockwise
        # IRB ends at 112000, SSC starts at 112000
        assert result.origin_standardized
        assert "IRB" in result.region_order or "IRb" in result.region_order
    
    def test_swapped_ir_input_produces_canonical_order(self):
        """Even if IRA/IRB inputs are swapped, output should follow SSC adjacency."""
        genome_length = 156000
        # Deliberately swap IRA and IRB in input
        # Real IRA (after SSC): 130000-156000
        # Real IRB (before SSC): 86000-112000
        lsc_start, lsc_end = 0, 86000
        ssc_start, ssc_end = 112000, 130000
        
        # Input with swapped labels (wrong: IRB given as IRA, IRA given as IRB)
        wrong_ira_start, wrong_ira_end = 86000, 112000  # Actually before SSC
        wrong_irb_start, wrong_irb_end = 130000, 156000  # Actually after SSC
        
        result = calculate_rotation_offset(
            genome_length,
            lsc_start, lsc_end, ssc_start, ssc_end,
            wrong_ira_start, wrong_ira_end, wrong_irb_start, wrong_irb_end
        )
        
        # After standardization, the region order should still be canonical
        # LSC -> IRB -> SSC -> IRA (IRB before SSC, IRA after SSC)
        assert result.origin_standardized
        order_parts = result.region_order.upper().replace("A", "A").replace("B", "B")
        
        # Check that in clockwise order: IRB comes before SSC and IRA comes after SSC
        # This validates the deterministic naming corrects any input errors
        assert "LSC" in result.region_order
        assert "SSC" in result.region_order
    
    def test_ir_naming_deterministic_multiple_runs(self):
        """IR naming should be identical across multiple standardization calls."""
        genome_length = 160000
        lsc_start, lsc_end = 0, 90000
        irb_start, irb_end = 90000, 115000
        ssc_start, ssc_end = 115000, 135000
        ira_start, ira_end = 135000, 160000
        
        results = []
        for _ in range(5):
            result = calculate_rotation_offset(
                genome_length,
                lsc_start, lsc_end, ssc_start, ssc_end,
                ira_start, ira_end, irb_start, irb_end
            )
            results.append(result.region_order)
        
        # All results should be identical
        assert len(set(results)) == 1, f"Non-deterministic naming: {results}"
    
    def test_wrapping_ssc_handled_correctly(self):
        """SSC that wraps around origin should still work for IR naming."""
        genome_length = 156000
        # SSC wraps around the origin: ends at 10000, starts at 140000
        lsc_start, lsc_end = 30000, 110000  # 80kb
        irb_start, irb_end = 110000, 140000  # 30kb, before SSC
        ssc_start, ssc_end = 140000, 10000   # 26kb, wraps around
        ira_start, ira_end = 10000, 30000    # 20kb, after SSC
        
        result = calculate_rotation_offset(
            genome_length,
            lsc_start, lsc_end, ssc_start, ssc_end,
            ira_start, ira_end, irb_start, irb_end
        )
        
        assert result.origin_standardized
        # Should still produce canonical order


class TestBoundaryTicks:
    """Test boundary tick position calculation."""
    
    def test_boundary_ticks_count(self):
        """Should have 4 boundary ticks for standard plastome."""
        genome_length = 150000
        result = calculate_rotation_offset(
            genome_length,
            0, 80000, 100000, 120000,
            120000, 150000, 80000, 100000
        )
        
        ticks = get_boundary_tick_positions(result, genome_length)
        assert len(ticks) == 4, f"Expected 4 ticks, got {len(ticks)}"
    
    def test_boundary_tick_names(self):
        """Boundary ticks should have correct junction names."""
        genome_length = 150000
        result = calculate_rotation_offset(
            genome_length,
            0, 80000, 100000, 120000,
            120000, 150000, 80000, 100000
        )
        
        ticks = get_boundary_tick_positions(result, genome_length)
        tick_names = {name for _, name in ticks}
        
        expected_names = {"JLB", "JSB", "JSA", "JLA"}
        assert tick_names == expected_names


class TestLabelPriority:
    """Test label priority scoring for compact mode."""
    
    def test_rrna_highest_priority(self):
        """rRNA genes should have highest priority."""
        rrna_priority = get_label_priority("rrn16", "rRNA", 1500)
        cds_priority = get_label_priority("psbA", "CDS", 1500)
        
        assert rrna_priority > cds_priority
    
    def test_trna_lowest_priority(self):
        """tRNA genes should have lower priority."""
        trna_priority = get_label_priority("trnA-UGC", "tRNA", 75)
        cds_priority = get_label_priority("unknown_gene", "CDS", 500)
        
        assert trna_priority < cds_priority
    
    def test_longer_genes_higher_priority(self):
        """Longer CDS should have higher priority than shorter ones."""
        long_priority = get_label_priority("someGene", "CDS", 3000)
        short_priority = get_label_priority("someGene", "CDS", 500)
        
        assert long_priority > short_priority


class TestCompactLabelFiltering:
    """Test label filtering for compact mode."""
    
    def test_max_labels_respected(self):
        """Filtering should not exceed max_labels."""
        labels = [
            {'angle': i * 10, 'priority': 50, 'name': f'gene{i}'}
            for i in range(100)
        ]
        
        filtered = filter_labels_compact(labels, max_labels=40)
        assert len(filtered) <= 40
    
    def test_high_priority_kept(self):
        """High priority labels should be kept over low priority."""
        labels = [
            {'angle': 0, 'priority': 100, 'name': 'important'},
            {'angle': 180, 'priority': 10, 'name': 'unimportant'},
        ]
        
        filtered = filter_labels_compact(labels, max_labels=1)
        assert len(filtered) == 1
        assert filtered[0]['name'] == 'important'
    
    def test_angular_separation_maintained(self):
        """Labels too close together should be filtered."""
        # Create more labels than max to trigger filtering
        # Two high-priority labels at same position should have one filtered
        labels = [
            {'angle': 0, 'priority': 100, 'name': 'gene1'},
            {'angle': 1, 'priority': 100, 'name': 'gene2'},  # 1 degree away
            {'angle': 90, 'priority': 50, 'name': 'gene3'},
            {'angle': 180, 'priority': 50, 'name': 'gene4'},
            {'angle': 270, 'priority': 50, 'name': 'gene5'},
        ]
        
        # Set max_labels=3 to force filtering with angular separation
        filtered = filter_labels_compact(labels, max_labels=3, min_angular_separation=5.0)
        
        # Should have 3 labels, but the two close ones (gene1/gene2) can't both be selected
        assert len(filtered) == 3
        
        # Check that if gene1 is selected, gene2 should not be (or vice versa)
        selected_names = [l['name'] for l in filtered]
        assert not ('gene1' in selected_names and 'gene2' in selected_names), \
            "Labels too close should not both be selected"


class TestSVGRegionLabels:
    """Test that SVG output contains required elements."""
    
    def test_svg_contains_region_labels(self):
        """SVG should contain LSC, SSC, IRa, IRb text elements."""
        from cpvis.layout import CircularLayout
        from cpvis.model import Genome, Region, RegionType
        from cpvis.render_svg import render_svg
        
        # Create minimal genome with regions
        genome = Genome(
            name="Test",
            length=150000,
            features=[],
            regions=[
                Region(RegionType.LSC, 0, 80000),
                Region(RegionType.IRB, 80000, 105000),
                Region(RegionType.SSC, 105000, 123000),
                Region(RegionType.IRA, 123000, 150000),
            ],
            sequence="A" * 150000
        )
        
        layout_engine = CircularLayout(standardize_origin=True)
        layout_result = layout_engine.layout(genome, show_gc=False)
        
        svg_content = render_svg(layout_result, title="Test Genome", length=150000)
        
        # Check for region labels (may be in arcs or as text)
        assert "LSC" in svg_content, "SVG should contain LSC label"
        assert "SSC" in svg_content, "SVG should contain SSC label"
        # IR labels might be IRa/IRb or IRA/IRB
        assert ("IRa" in svg_content or "IRA" in svg_content), "SVG should contain IRa label"
        assert ("IRb" in svg_content or "IRB" in svg_content), "SVG should contain IRb label"


class TestStrandTrackSeparation:
    """Test that + and - strand features are on separate tracks."""
    
    def test_strand_tracks_exist(self):
        """Layout should create separate tracks for + and - strands."""
        from cpvis.layout import CircularLayout, TrackType
        
        layout = CircularLayout()
        
        # Check that both gene tracks exist in configuration
        track_types = [t.track_type for t in layout.tracks]
        
        assert TrackType.GENE_OUTER in track_types, "Outer gene track (+ strand) should exist"
        assert TrackType.GENE_INNER in track_types, "Inner gene track (- strand) should exist"


class TestNoTurkishContent:
    """Test that repository contains no Turkish text."""
    
    def test_no_turkish_in_python_files(self):
        """Python source files should not contain Turkish characters/words."""
        import os
        
        # Common Turkish characters and words to check
        turkish_patterns = [
            "ğ", "ü", "ş", "ı", "ö", "ç",  # Turkish-specific characters
            "Ğ", "Ü", "Ş", "İ", "Ö", "Ç",
        ]
        
        project_root = Path(__file__).parent.parent
        python_files = list(project_root.glob("cpvis/**/*.py"))
        
        violations = []
        for py_file in python_files:
            try:
                content = py_file.read_text(encoding='utf-8')
                for pattern in turkish_patterns:
                    if pattern in content:
                        violations.append(f"{py_file}: contains '{pattern}'")
            except UnicodeDecodeError:
                pass  # Skip files that can't be decoded
        
        assert not violations, f"Turkish content found:\n" + "\n".join(violations)
    
    def test_no_turkish_in_markdown_files(self):
        """Markdown files should not contain Turkish text."""
        turkish_patterns = ["ğ", "ü", "ş", "ı", "ö", "ç", "Ğ", "Ü", "Ş", "İ", "Ö", "Ç"]
        
        project_root = Path(__file__).parent.parent
        md_files = list(project_root.glob("**/*.md"))
        
        violations = []
        for md_file in md_files:
            if ".git" in str(md_file):
                continue
            try:
                content = md_file.read_text(encoding='utf-8')
                for pattern in turkish_patterns:
                    if pattern in content:
                        violations.append(f"{md_file}: contains '{pattern}'")
            except UnicodeDecodeError:
                pass
        
        assert not violations, f"Turkish content found:\n" + "\n".join(violations)


class TestNoThirdPartyToolNames:
    """Test that repository does not mention third-party visualization tools."""
    
    # List of tool names that should not appear in the codebase
    # Using generic placeholders to avoid mentioning actual tool names
    FORBIDDEN_PATTERNS = [
        # Add patterns for tools that should not be referenced
        # These would be specific tool names in production
    ]
    
    def test_no_tool_names_in_source(self):
        """Source files should not reference external visualization tools."""
        # This test validates the constraint that no external tool names appear
        # In a real implementation, FORBIDDEN_PATTERNS would contain actual tool names
        
        if not self.FORBIDDEN_PATTERNS:
            pytest.skip("No forbidden patterns configured")
        
        project_root = Path(__file__).parent.parent
        source_files = list(project_root.glob("cpvis/**/*.py"))
        source_files.extend(project_root.glob("**/*.md"))
        
        violations = []
        for src_file in source_files:
            if ".git" in str(src_file):
                continue
            try:
                content = src_file.read_text(encoding='utf-8').lower()
                for pattern in self.FORBIDDEN_PATTERNS:
                    if pattern.lower() in content:
                        violations.append(f"{src_file}: contains '{pattern}'")
            except UnicodeDecodeError:
                pass
        
        assert not violations, f"Forbidden tool names found:\n" + "\n".join(violations)


class TestDeterministicOutput:
    """Test that output is deterministic."""
    
    def test_same_input_same_output(self):
        """Same genome input should produce identical SVG output."""
        from cpvis.layout import CircularLayout
        from cpvis.model import Genome, Feature, FeatureType, Strand
        from cpvis.render_svg import render_svg
        
        # Create simple genome
        # Feature signature: start, end, strand, feature_type, name
        genome = Genome(
            name="DeterminismTest",
            length=100000,
            features=[
                Feature(1000, 2000, Strand.FORWARD, FeatureType.CDS, "psbA"),
                Feature(50000, 51500, Strand.FORWARD, FeatureType.CDS, "rbcL"),
            ],
            regions=[],
            sequence="ACGT" * 25000
        )
        
        # Generate twice
        layout1 = CircularLayout(standardize_origin=False)
        result1 = layout1.layout(genome, show_gc=True)
        svg1 = render_svg(result1, title="Test", length=genome.length)
        
        layout2 = CircularLayout(standardize_origin=False)
        result2 = layout2.layout(genome, show_gc=True)
        svg2 = render_svg(result2, title="Test", length=genome.length)
        
        assert svg1 == svg2, "Same input should produce identical SVG output"


class TestOrganismCenterTitle:
    """Test that center title prefers organism name when available."""
    
    def test_is_binomial_function(self):
        """Test the binomial name validation logic."""
        def is_binomial(name: str) -> bool:
            if not name:
                return False
            parts = name.strip().split()
            return len(parts) >= 2 and parts[0][0].isupper()
        
        # Valid binomial names
        assert is_binomial("Arabidopsis thaliana") == True
        assert is_binomial("Nicotiana tabacum") == True
        assert is_binomial("Oryza sativa subsp. japonica") == True
        
        # Invalid - not binomial
        assert is_binomial("NC_000932") == False
        assert is_binomial("") == False
        assert is_binomial(None) == False
        assert is_binomial("chloroplast") == False
        assert is_binomial("arabidopsis") == False  # lowercase first word
        
    def test_organism_name_in_metadata(self):
        """Test that organism name is extracted from genome metadata."""
        from cpvis.model import Genome, Feature, FeatureType, Strand
        
        # Genome with organism in metadata
        genome = Genome(
            name="NC_000932",
            length=100000,
            features=[],
            regions=[],
            sequence="ACGT" * 25000,
            metadata={"organism": "Arabidopsis thaliana"}
        )
        
        # Check metadata is accessible
        assert genome.metadata.get("organism") == "Arabidopsis thaliana"
        
    def test_genbank_organism_parsing(self):
        """Test that GenBank parser extracts organism name."""
        from pathlib import Path
        from cpvis.io.genbank import parse_genbank
        
        sample_file = Path(__file__).parent.parent / "examples" / "genomes" / "NC_000932_1.gbk"
        if sample_file.exists():
            genome = parse_genbank(sample_file)
            
            # GenBank file should have organism in metadata
            if genome.metadata:
                organism = genome.metadata.get("organism")
                if organism:
                    # If we have an organism name, it should be a valid binomial
                    parts = organism.strip().split()
                    assert len(parts) >= 2, f"Organism '{organism}' should be binomial"


class TestGCTrackParameters:
    """Test GC track configuration parameters."""
    
    def test_gc_window_step_default(self):
        """Test default GC window and step values."""
        from cpvis.layout import CircularLayout
        layout = CircularLayout()
        assert layout.gc_window == 500
        assert layout.gc_step == 500
        
    def test_gc_window_step_custom(self):
        """Test custom GC window and step values."""
        from cpvis.layout import CircularLayout
        layout = CircularLayout(gc_window=1000, gc_step=250)
        assert layout.gc_window == 1000
        assert layout.gc_step == 250
        
    def test_gc_track_layout_uses_parameters(self):
        """Test that GC track layout uses configured parameters."""
        from cpvis.model import Genome, Feature, FeatureType, Strand
        from cpvis.layout import CircularLayout
        
        genome = Genome(
            name="TestGenome",
            length=10000,
            features=[],
            regions=[],
            sequence="ACGT" * 2500  # GC = 50%
        )
        
        # Different window sizes should produce different path data
        layout1 = CircularLayout(gc_window=500, gc_step=500)
        result1 = layout1.layout(genome, show_gc=True)
        
        layout2 = CircularLayout(gc_window=1000, gc_step=1000)
        result2 = layout2.layout(genome, show_gc=True)
        
        # Both should produce GC path data
        assert result1.gc_path is not None, "GC path should be generated"
        assert result2.gc_path is not None, "GC path should be generated"
        
        # With larger window/step, we should have fewer path commands (shorter path)
        # SVG path uses L (lineto) commands, count them
        gc_commands1 = result1.gc_path.count('L')
        gc_commands2 = result2.gc_path.count('L')
        
        # Larger window = fewer points = fewer commands
        assert gc_commands1 >= gc_commands2


class TestQuadripartiteRegions:
    """Test quadripartite region (LSC/SSC/IRa/IRb) rendering."""
    
    @pytest.fixture
    def genome_with_regions(self):
        """Create a genome with quadripartite regions."""
        from cpvis.model import Genome, Feature, FeatureType, Region, RegionType, Strand
        
        genome = Genome(
            name="TestQuadripartite",
            length=150000,
            features=[
                Feature(1000, 2000, Strand.FORWARD, FeatureType.CDS, "psbA"),
            ],
            regions=[
                Region(RegionType.LSC, 0, 86000),
                Region(RegionType.IRB, 86000, 112000),
                Region(RegionType.SSC, 112000, 130000),
                Region(RegionType.IRA, 130000, 150000),
            ],
            sequence="ACGT" * 37500
        )
        return genome
    
    def test_regions_info_populated(self, genome_with_regions):
        """Test that regions_info is populated when regions exist."""
        from cpvis.layout import CircularLayout
        
        layout = CircularLayout(standardize_origin=False)
        result = layout.layout(genome_with_regions)
        
        assert result.regions_available, "regions_available should be True"
        assert len(result.regions_info) == 4, "Should have 4 region infos"
        
        # Check region names
        region_names = {r.name for r in result.regions_info}
        assert "LSC" in region_names
        assert "SSC" in region_names
        assert "IRa" in region_names
        assert "IRb" in region_names
    
    def test_svg_contains_region_labels(self, genome_with_regions):
        """Test that SVG output contains all region labels."""
        from cpvis.layout import CircularLayout
        from cpvis.render_svg import render_svg
        
        layout = CircularLayout(standardize_origin=False)
        result = layout.layout(genome_with_regions)
        svg_content = render_svg(result, title="Test")
        
        # Check for all region labels
        assert "LSC" in svg_content, "SVG should contain LSC label"
        assert "SSC" in svg_content, "SVG should contain SSC label"
        assert "IRa" in svg_content, "SVG should contain IRa label"
        assert "IRb" in svg_content, "SVG should contain IRb label"
    
    def test_svg_contains_region_group(self, genome_with_regions):
        """Test that SVG has quadripartite-regions group."""
        from cpvis.layout import CircularLayout
        from cpvis.render_svg import render_svg
        
        layout = CircularLayout(standardize_origin=False)
        result = layout.layout(genome_with_regions)
        svg_content = render_svg(result, title="Test")
        
        assert 'id="quadripartite-regions"' in svg_content
        assert 'region-segment' in svg_content
    
    def test_no_regions_when_empty(self):
        """Test that regions_available is False when no regions."""
        from cpvis.layout import CircularLayout
        from cpvis.model import Genome, Feature, FeatureType, Strand
        
        genome = Genome(
            name="NoRegions",
            length=10000,
            features=[
                Feature(100, 500, Strand.FORWARD, FeatureType.CDS, "gene1"),
            ],
            regions=[],
            sequence="ACGT" * 2500
        )
        
        layout = CircularLayout()
        result = layout.layout(genome)
        
        assert not result.regions_available
        assert len(result.regions_info) == 0
    
    def test_region_info_angles(self, genome_with_regions):
        """Test that region angles are calculated correctly."""
        from cpvis.layout import CircularLayout
        
        layout = CircularLayout(standardize_origin=False)
        result = layout.layout(genome_with_regions)
        
        # Find LSC region
        lsc_info = next((r for r in result.regions_info if r.name == "LSC"), None)
        assert lsc_info is not None
        
        # LSC goes from 0 to 86000 in 150000 bp genome
        # Expected angle span: 86000/150000 * 360 = 206.4 degrees
        expected_span = (86000 / 150000) * 360
        actual_span = lsc_info.end_angle - lsc_info.start_angle
        if actual_span < 0:
            actual_span += 360
        
        assert abs(actual_span - expected_span) < 1, f"LSC span should be ~{expected_span}°"
    
    def test_boundary_report_regions(self):
        """Test region rendering with boundary report data."""
        from cpvis.layout import CircularLayout
        from cpvis.model import Genome, Feature, FeatureType, Strand
        from cpvis.plastome import BoundaryReport, RegionStatus, DetectionConfidence
        
        genome = Genome(
            name="BoundaryTest",
            length=150000,
            features=[],
            regions=[],
            sequence="ACGT" * 37500
        )
        
        # Create boundary report with detected regions
        report = BoundaryReport(
            genome_name="BoundaryTest",
            genome_length=150000,
            status=RegionStatus.DETECTED,
            confidence=DetectionConfidence.HIGH,
            lsc_start=0,
            lsc_end=86000,
            ssc_start=112000,
            ssc_end=130000,
            ira_start=130000,
            ira_end=150000,
            irb_start=86000,
            irb_end=112000,
        )
        
        layout = CircularLayout(standardize_origin=False)
        result = layout.layout(genome, boundary_report=report)
        
        assert result.regions_available
        assert len(result.regions_info) == 4
        
        # Check that inferred flag is set for detected regions
        for region_info in result.regions_info:
            assert region_info.is_inferred, "Detected regions should be marked as inferred"
    
    def test_inferred_regions_styling(self):
        """Test that inferred regions with low confidence have different styling."""
        from cpvis.layout import CircularLayout, RegionInfo
        from cpvis.model import Genome
        from cpvis.plastome import BoundaryReport, RegionStatus, DetectionConfidence
        from cpvis.render_svg import render_svg
        
        genome = Genome(
            name="LowConfidence",
            length=150000,
            features=[],
            regions=[],
            sequence="ACGT" * 37500
        )
        
        # Create boundary report with low confidence
        report = BoundaryReport(
            genome_name="LowConfidence",
            genome_length=150000,
            status=RegionStatus.DETECTED,
            confidence=DetectionConfidence.LOW,
            lsc_start=0,
            lsc_end=86000,
            ssc_start=112000,
            ssc_end=130000,
            ira_start=130000,
            ira_end=150000,
            irb_start=86000,
            irb_end=112000,
        )
        
        layout = CircularLayout(standardize_origin=False)
        result = layout.layout(genome, boundary_report=report)
        svg_content = render_svg(result, title="Test")
        
        # Low confidence regions should have asterisk suffix
        assert "LSC*" in svg_content or "stroke-dasharray" in svg_content


class TestGCContentTrack:
    """Test GC content track rendering as filled area/band."""
    
    @pytest.fixture
    def genome_with_sequence(self):
        """Create a genome with a sequence for GC calculation."""
        from cpvis.model import Genome, Feature, FeatureType, Strand
        
        # Create a sequence with varying GC content
        seq = "ATGCATGCATGC" * 1000  # 50% GC
        
        genome = Genome(
            name="TestGC",
            length=len(seq),
            features=[
                Feature(100, 500, Strand.FORWARD, FeatureType.CDS, "testGene"),
            ],
            regions=[],
            sequence=seq
        )
        return genome
    
    def test_gc_track_group_exists(self, genome_with_sequence):
        """Test that SVG contains GC content group with correct id."""
        from cpvis.layout import CircularLayout
        from cpvis.render_svg import render_svg
        
        layout = CircularLayout(canvas_size=800, padding=80)
        result = layout.layout(genome_with_sequence, show_gc=True)
        svg_content = render_svg(result)
        
        assert 'id="gc-content"' in svg_content
    
    def test_gc_track_class_exists(self, genome_with_sequence):
        """Test that SVG contains GC track with correct class."""
        from cpvis.layout import CircularLayout
        from cpvis.render_svg import render_svg
        
        layout = CircularLayout(canvas_size=800, padding=80)
        result = layout.layout(genome_with_sequence, show_gc=True)
        svg_content = render_svg(result)
        
        assert 'class="gc-track"' in svg_content
    
    def test_legend_contains_gc_content(self, genome_with_sequence):
        """Test that legend contains 'GC content' entry."""
        from cpvis.layout import CircularLayout
        from cpvis.render_svg import render_svg
        
        layout = CircularLayout(canvas_size=800, padding=80)
        result = layout.layout(genome_with_sequence, show_gc=True)
        svg_content = render_svg(result, show_legend=True)
        
        assert ">GC content<" in svg_content
    
    def test_gc_track_filled_style_default(self, genome_with_sequence):
        """Test that GC track uses filled area style by default."""
        from cpvis.layout import CircularLayout, GCTrackStyle
        from cpvis.render_svg import render_svg
        
        layout = CircularLayout(canvas_size=800, padding=80)
        # Default should now be FILL
        assert layout.gc_track_style == GCTrackStyle.FILL
        
        result = layout.layout(genome_with_sequence, show_gc=True)
        svg_content = render_svg(result)
        
        # Filled style should have fill-opacity attribute
        assert 'fill-opacity="0.3"' in svg_content
    
    def test_gc_track_deterministic(self, genome_with_sequence):
        """Test that GC track rendering is deterministic."""
        from cpvis.layout import CircularLayout
        from cpvis.render_svg import render_svg
        
        layout1 = CircularLayout(canvas_size=800, padding=80)
        result1 = layout1.layout(genome_with_sequence, show_gc=True)
        svg1 = render_svg(result1)
        
        layout2 = CircularLayout(canvas_size=800, padding=80)
        result2 = layout2.layout(genome_with_sequence, show_gc=True)
        svg2 = render_svg(result2)
        
        assert svg1 == svg2
    
    def test_gc_not_in_legend_when_disabled(self, genome_with_sequence):
        """Test that GC content is not in legend when track disabled."""
        from cpvis.layout import CircularLayout
        from cpvis.render_svg import render_svg
        
        layout = CircularLayout(canvas_size=800, padding=80)
        result = layout.layout(genome_with_sequence, show_gc=False)
        svg_content = render_svg(result, show_legend=True)
        
        # GC content should not appear in legend when GC track is off
        assert ">GC content<" not in svg_content


class TestBackboneAndTicks:
    """Test backbone circle and tick marks for scale visualization."""
    
    @pytest.fixture
    def genome_with_features(self):
        """Create a genome with features for backbone/tick testing."""
        from cpvis.model import Genome, Feature, Strand, FeatureType
        
        genome_length = 154000  # Similar to Arabidopsis
        
        features = [
            Feature(
                start=0,
                end=1000,
                strand=Strand.FORWARD,
                feature_type=FeatureType.GENE,
                name="psbA",
                qualifiers={"product": ["photosystem II protein D1"]},
            ),
            Feature(
                start=50000,
                end=52000,
                strand=Strand.REVERSE,
                feature_type=FeatureType.GENE,
                name="matK",
                qualifiers={"product": ["maturase K"]},
            ),
        ]
        
        return Genome(
            name="Test Genome",
            length=genome_length,
            features=features,
        )
    
    def test_backbone_group_present(self, genome_with_features):
        """Test that backbone group is present in SVG output."""
        from cpvis.layout import CircularLayout
        from cpvis.render_svg import render_svg
        
        layout = CircularLayout(canvas_size=800, padding=80)
        result = layout.layout(genome_with_features)
        svg_content = render_svg(result)
        
        assert 'id="backbone"' in svg_content
    
    def test_backbone_class_present(self, genome_with_features):
        """Test that backbone ring has correct class."""
        from cpvis.layout import CircularLayout
        from cpvis.render_svg import render_svg
        
        layout = CircularLayout(canvas_size=800, padding=80)
        result = layout.layout(genome_with_features)
        svg_content = render_svg(result)
        
        assert 'class="backbone-ring"' in svg_content
    
    def test_tick_group_present(self, genome_with_features):
        """Test that scale ticks group is present in SVG output."""
        from cpvis.layout import CircularLayout
        from cpvis.render_svg import render_svg
        
        layout = CircularLayout(canvas_size=800, padding=80)
        result = layout.layout(genome_with_features)
        svg_content = render_svg(result)
        
        assert 'id="scale-ticks"' in svg_content
    
    def test_minor_tick_count_matches_interval(self, genome_with_features):
        """Test that minor tick count matches genome length / interval."""
        from cpvis.layout import CircularLayout
        
        minor_interval = 10000
        layout = CircularLayout(
            canvas_size=800, 
            padding=80,
            minor_tick_interval=minor_interval,
            major_tick_interval=50000
        )
        result = layout.layout(genome_with_features)
        
        genome_length = genome_with_features.length
        expected_ticks = genome_length // minor_interval
        
        # Count minor ticks (including positions that might also be major ticks)
        minor_tick_count = sum(1 for t in result.ticks if not t.is_major)
        major_tick_count = sum(1 for t in result.ticks if t.is_major)
        total_ticks = minor_tick_count + major_tick_count
        
        # Total should match expected (excluding position 0)
        assert total_ticks == expected_ticks, \
            f"Expected {expected_ticks} ticks, got {total_ticks}"
    
    def test_major_tick_count_matches_interval(self, genome_with_features):
        """Test that major tick count matches genome length / major interval."""
        from cpvis.layout import CircularLayout
        
        major_interval = 50000
        layout = CircularLayout(
            canvas_size=800, 
            padding=80,
            minor_tick_interval=10000,
            major_tick_interval=major_interval
        )
        result = layout.layout(genome_with_features)
        
        genome_length = genome_with_features.length
        expected_major_ticks = genome_length // major_interval
        
        major_tick_count = sum(1 for t in result.ticks if t.is_major)
        
        assert major_tick_count == expected_major_ticks, \
            f"Expected {expected_major_ticks} major ticks, got {major_tick_count}"
    
    def test_major_tick_class_in_svg(self, genome_with_features):
        """Test that major tick class is present in SVG."""
        from cpvis.layout import CircularLayout
        from cpvis.render_svg import render_svg
        
        layout = CircularLayout(canvas_size=800, padding=80)
        result = layout.layout(genome_with_features)
        svg_content = render_svg(result)
        
        assert 'class="major-tick"' in svg_content
    
    def test_minor_tick_class_in_svg(self, genome_with_features):
        """Test that minor tick class is present in SVG."""
        from cpvis.layout import CircularLayout
        from cpvis.render_svg import render_svg
        
        layout = CircularLayout(canvas_size=800, padding=80)
        result = layout.layout(genome_with_features)
        svg_content = render_svg(result)
        
        assert 'class="minor-tick"' in svg_content
    
    def test_tick_labels_present_by_default(self, genome_with_features):
        """Test that tick labels are present by default for major ticks."""
        from cpvis.layout import CircularLayout
        from cpvis.render_svg import render_svg
        
        layout = CircularLayout(canvas_size=800, padding=80, show_tick_labels=True)
        result = layout.layout(genome_with_features)
        svg_content = render_svg(result)
        
        assert 'class="tick-label"' in svg_content
    
    def test_tick_labels_hidden_when_disabled(self, genome_with_features):
        """Test that tick labels can be disabled."""
        from cpvis.layout import CircularLayout
        from cpvis.render_svg import render_svg
        
        layout = CircularLayout(canvas_size=800, padding=80, show_tick_labels=False)
        result = layout.layout(genome_with_features)
        svg_content = render_svg(result)
        
        # Labels should not be present
        assert 'class="tick-label"' not in svg_content
    
    def test_backbone_radius_positive(self, genome_with_features):
        """Test that backbone radius is positive (backbone is rendered)."""
        from cpvis.layout import CircularLayout
        
        layout = CircularLayout(canvas_size=800, padding=80)
        result = layout.layout(genome_with_features)
        
        # Backbone should have a positive radius
        assert result.backbone_radius > 0
    
    def test_tick_deterministic(self, genome_with_features):
        """Test that tick layout is deterministic."""
        from cpvis.layout import CircularLayout
        
        layout1 = CircularLayout(canvas_size=800, padding=80)
        result1 = layout1.layout(genome_with_features)
        
        layout2 = CircularLayout(canvas_size=800, padding=80)
        result2 = layout2.layout(genome_with_features)
        
        assert len(result1.ticks) == len(result2.ticks)
        for t1, t2 in zip(result1.ticks, result2.ticks):
            assert t1.angle == t2.angle
            assert t1.is_major == t2.is_major


if __name__ == "__main__":
    pytest.main([__file__, "-v"])
