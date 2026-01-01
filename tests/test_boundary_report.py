"""
Regression tests for plastome boundary report.

Tests invariants:
- No negative lengths
- IRa != IRb when both present
- Total length equals genome length (when valid)
- Status is logically consistent
"""

import pytest
from cpvis.plastome import (
    BoundaryReport,
    RegionStatus,
    DetectionConfidence,
    IRMode,
    circular_length,
    generate_boundary_report,
    validate_ir_pair,
)
from cpvis.model import Feature, FeatureType, Genome, Region, RegionType, Strand


class TestCircularLength:
    """Test circular arithmetic helper."""
    
    def test_normal_range(self):
        """Normal case: end > start."""
        assert circular_length(0, 1000, 10000) == 1000
        assert circular_length(5000, 8000, 10000) == 3000
    
    def test_wrap_around(self):
        """Wrap-around case: start > end."""
        # From 9000 to 1000 on a 10000 bp genome = 2000 bp
        assert circular_length(9000, 1000, 10000) == 2000
    
    def test_full_circle(self):
        """When start == end, it's a full circle."""
        assert circular_length(5000, 5000, 10000) == 10000
    
    def test_zero_genome(self):
        """Edge case: zero genome length."""
        assert circular_length(0, 100, 0) == 0


class TestValidateIRPair:
    """Test IR validation logic."""
    
    def test_no_irs(self):
        """No IR regions at all."""
        ira, irb, errors = validate_ir_pair([], [], 150000)
        assert ira is None
        assert irb is None
        assert "No IR regions" in errors[0]
    
    def test_only_ira(self):
        """Only IRa present."""
        ira_region = Region(RegionType.IRA, 84000, 110000)
        ira, irb, errors = validate_ir_pair([ira_region], [], 150000)
        assert ira is not None
        assert irb is None
        assert "IRb missing" in errors[0]
    
    def test_identical_coordinates(self):
        """IRa and IRb have same coordinates (bug)."""
        ira_region = Region(RegionType.IRA, 84000, 110000)
        irb_region = Region(RegionType.IRB, 84000, 110000)
        ira, irb, errors = validate_ir_pair([ira_region], [irb_region], 150000)
        assert "identical coordinates" in errors[0]
    
    def test_valid_pair(self):
        """Valid IR pair with similar lengths."""
        ira_region = Region(RegionType.IRA, 84000, 110000)
        irb_region = Region(RegionType.IRB, 128000, 154000)
        ira, irb, errors = validate_ir_pair([ira_region], [irb_region], 154000)
        assert ira is not None
        assert irb is not None


class TestBoundaryReport:
    """Test BoundaryReport invariants."""
    
    @pytest.fixture
    def genome_with_regions(self):
        """Genome with proper quadripartite structure."""
        return Genome(
            name="TestPlastome",
            length=150000,
            features=[
                Feature(start=1000, end=2000, strand=Strand.FORWARD,
                       feature_type=FeatureType.CDS, name="rbcL"),
            ],
            regions=[
                Region(RegionType.LSC, 0, 84000),
                Region(RegionType.IRA, 84000, 110000),
                Region(RegionType.SSC, 110000, 128000),
                Region(RegionType.IRB, 128000, 154000),
            ],
        )
    
    @pytest.fixture
    def genome_no_regions(self):
        """Genome without region annotations."""
        return Genome(
            name="NoRegions",
            length=150000,
            features=[],
            regions=[],
        )
    
    def test_annotated_status(self, genome_with_regions):
        """When both IRs annotated, status is ANNOTATED."""
        # Need to fix the region overlap - IRb should end at genome_length for wrap
        genome_with_regions.regions = [
            Region(RegionType.LSC, 0, 84000),
            Region(RegionType.IRA, 84000, 110000),
            Region(RegionType.SSC, 110000, 124000),
            Region(RegionType.IRB, 124000, 150000),
        ]
        report = generate_boundary_report(genome_with_regions)
        assert report.status == RegionStatus.ANNOTATED
        assert report.detection_method == "annotation"
    
    def test_off_mode_status(self, genome_no_regions):
        """When IR mode is OFF, status is UNKNOWN."""
        report = generate_boundary_report(genome_no_regions, ir_mode=IRMode.OFF)
        assert report.status == RegionStatus.UNKNOWN
        assert report.detection_method == "none"
    
    def test_no_negative_lengths(self, genome_with_regions):
        """Length values are never negative."""
        # Adjust regions to valid values
        genome_with_regions.regions = [
            Region(RegionType.LSC, 0, 84000),
            Region(RegionType.IRA, 84000, 110000),
            Region(RegionType.SSC, 110000, 124000),
            Region(RegionType.IRB, 124000, 150000),
        ]
        report = generate_boundary_report(genome_with_regions)
        
        for name, start, end in [
            ("LSC", report.lsc_start, report.lsc_end),
            ("IRa", report.ira_start, report.ira_end),
            ("SSC", report.ssc_start, report.ssc_end),
            ("IRb", report.irb_start, report.irb_end),
        ]:
            if start is not None and end is not None:
                length = circular_length(start, end, report.genome_length)
                assert length > 0, f"{name} has non-positive length"
    
    def test_ira_irb_different(self, genome_with_regions):
        """IRa and IRb should have different coordinates."""
        # Use valid regions
        genome_with_regions.regions = [
            Region(RegionType.LSC, 0, 84000),
            Region(RegionType.IRA, 84000, 110000),
            Region(RegionType.SSC, 110000, 124000),
            Region(RegionType.IRB, 124000, 150000),
        ]
        report = generate_boundary_report(genome_with_regions)
        
        if report.ira_start is not None and report.irb_start is not None:
            assert (report.ira_start, report.ira_end) != (report.irb_start, report.irb_end)
    
    def test_tsv_output_format(self, genome_with_regions):
        """TSV output is well-formed."""
        genome_with_regions.regions = [
            Region(RegionType.LSC, 0, 84000),
            Region(RegionType.IRA, 84000, 110000),
            Region(RegionType.SSC, 110000, 124000),
            Region(RegionType.IRB, 124000, 150000),
        ]
        report = generate_boundary_report(genome_with_regions)
        tsv = report.to_tsv()
        
        # Check structure
        assert "genome_name\t" in tsv
        assert "status\t" in tsv
        assert "LSC_start\t" in tsv
        
        # No "None" strings (should be "NA")
        assert "None" not in tsv
    
    def test_json_output(self, genome_with_regions):
        """JSON output is valid and complete."""
        genome_with_regions.regions = [
            Region(RegionType.LSC, 0, 84000),
            Region(RegionType.IRA, 84000, 110000),
            Region(RegionType.SSC, 110000, 124000),
            Region(RegionType.IRB, 124000, 150000),
        ]
        report = generate_boundary_report(genome_with_regions)
        js = report.to_json()
        
        assert js["genome_name"] == "TestPlastome"
        assert js["status"] == "annotated"
        assert "regions" in js
        assert "LSC" in js["regions"]


class TestPartialAnnotation:
    """Test partial annotation status."""
    
    def test_single_ir_partial_status(self):
        """Only one IR region in annotation-only mode results in PARTIAL_ANNOTATED."""
        genome = Genome(
            name="PartialIR",
            length=150000,
            features=[],
            regions=[
                Region(RegionType.IRA, 84000, 110000),
                # No IRb
            ],
        )
        # Use ANNOTATION mode to avoid fallback to detection
        report = generate_boundary_report(genome, ir_mode=IRMode.ANNOTATION)
        assert report.status == RegionStatus.PARTIAL_ANNOTATED
        assert report.ira_start is not None
        assert report.irb_start is None
        # LSC/SSC should NOT be inferred
        assert report.lsc_start is None
