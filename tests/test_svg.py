"""Tests for SVG rendering."""

import pytest
from pathlib import Path

from cpvis.layout import CircularLayout
from cpvis.model import Feature, FeatureType, Genome, Strand
from cpvis.render_svg import render_svg


class TestSVGOutput:
    @pytest.fixture
    def simple_genome(self):
        return Genome(
            name="TestGenome",
            length=10000,
            features=[
                Feature(start=100, end=600, strand=Strand.FORWARD,
                       feature_type=FeatureType.CDS, name="psbA"),
                Feature(start=1000, end=1500, strand=Strand.REVERSE,
                       feature_type=FeatureType.CDS, name="matK"),
                Feature(start=2000, end=2100, strand=Strand.FORWARD,
                       feature_type=FeatureType.TRNA, name="trnH-GUG"),
                Feature(start=3000, end=3200, strand=Strand.FORWARD,
                       feature_type=FeatureType.RRNA, name="rrn16"),
            ]
        )
    
    def test_svg_generation(self, simple_genome):
        layout = CircularLayout()
        result = layout.layout(simple_genome)
        svg_content = render_svg(result, title="Test")
        
        # Check it's valid SVG
        assert svg_content.startswith("<svg") or "<?xml" in svg_content[:100]
        assert "</svg>" in svg_content
    
    def test_svg_contains_features(self, simple_genome):
        layout = CircularLayout(whitelist={"psbA", "matK"})
        result = layout.layout(simple_genome)
        svg_content = render_svg(result)
        
        # Should contain labeled genes
        assert "psbA" in svg_content
        assert "matK" in svg_content
    
    def test_svg_file_output(self, simple_genome, tmp_path):
        layout = CircularLayout()
        result = layout.layout(simple_genome)
        
        output_file = tmp_path / "test.svg"
        render_svg(result, output_path=output_file)
        
        assert output_file.exists()
        content = output_file.read_text()
        assert "<svg" in content
    
    def test_svg_title(self, simple_genome):
        layout = CircularLayout()
        result = layout.layout(simple_genome)
        svg_content = render_svg(result, title="My Chloroplast")
        
        assert "My Chloroplast" in svg_content


class TestSVGDeterminism:
    def test_identical_svg_output(self):
        """Same genome should produce identical SVG content."""
        genome = Genome(
            name="Test",
            length=5000,
            features=[
                Feature(start=100, end=400, strand=Strand.FORWARD,
                       feature_type=FeatureType.CDS, name="gene1"),
            ]
        )
        
        layout = CircularLayout(canvas_size=600)
        
        result1 = layout.layout(genome)
        svg1 = render_svg(result1, title="Test")
        
        result2 = layout.layout(genome)
        svg2 = render_svg(result2, title="Test")
        
        assert svg1 == svg2


class TestExportFormats:
    """Test export to different formats (PDF, PNG, JPEG)."""
    
    @pytest.fixture
    def svg_file(self, tmp_path):
        """Create a test SVG file."""
        from cpvis.layout import CircularLayout
        from cpvis.model import Feature, FeatureType, Genome, Strand
        from cpvis.render_svg import render_svg
        
        genome = Genome(
            name="ExportTest",
            length=10000,
            features=[
                Feature(start=100, end=600, strand=Strand.FORWARD,
                       feature_type=FeatureType.CDS, name="test_gene"),
            ]
        )
        
        layout = CircularLayout()
        result = layout.layout(genome)
        svg_path = tmp_path / "test.svg"
        render_svg(result, output_path=svg_path, title="Export Test")
        return svg_path
    
    def test_png_export(self, svg_file, tmp_path):
        """Test PNG export."""
        pytest.importorskip("cairosvg")
        from cpvis.render_svg import convert_to_format
        
        png_path = tmp_path / "test.png"
        convert_to_format(svg_file, png_path, "png", dpi=150)
        
        assert png_path.exists()
        assert png_path.stat().st_size > 0
        
        # Verify it's a valid PNG (check magic bytes)
        with open(png_path, 'rb') as f:
            magic = f.read(8)
            assert magic[:4] == b'\x89PNG'
    
    def test_pdf_export(self, svg_file, tmp_path):
        """Test PDF export."""
        pytest.importorskip("cairosvg")
        from cpvis.render_svg import convert_to_format
        
        pdf_path = tmp_path / "test.pdf"
        convert_to_format(svg_file, pdf_path, "pdf")
        
        assert pdf_path.exists()
        assert pdf_path.stat().st_size > 0
        
        # Verify it's a valid PDF (check magic bytes)
        with open(pdf_path, 'rb') as f:
            magic = f.read(5)
            assert magic == b'%PDF-'
    
    def test_jpeg_export(self, svg_file, tmp_path):
        """Test JPEG export."""
        pytest.importorskip("cairosvg")
        pytest.importorskip("PIL")
        from cpvis.render_svg import convert_to_format
        
        jpeg_path = tmp_path / "test.jpeg"
        convert_to_format(svg_file, jpeg_path, "jpeg", dpi=150)
        
        assert jpeg_path.exists()
        assert jpeg_path.stat().st_size > 0
        
        # Verify it's a valid JPEG (check magic bytes)
        with open(jpeg_path, 'rb') as f:
            magic = f.read(2)
            assert magic == b'\xff\xd8'  # JPEG magic bytes
    
    def test_invalid_format_raises_error(self, svg_file, tmp_path):
        """Test that invalid format raises ValueError."""
        pytest.importorskip("cairosvg")
        from cpvis.render_svg import convert_to_format
        
        with pytest.raises(ValueError, match="Unsupported format"):
            convert_to_format(svg_file, tmp_path / "test.xyz", "xyz")
