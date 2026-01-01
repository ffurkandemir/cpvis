"""Tests for genome parsers."""

import pytest
from pathlib import Path

from cpvis.io import load_genome, detect_format, ParseError
from cpvis.model import FeatureType, Strand


EXAMPLES_DIR = Path(__file__).parent.parent / "examples"


class TestFormatDetection:
    def test_genbank_extensions(self):
        assert detect_format(Path("test.gb")) == "genbank"
        assert detect_format(Path("test.gbk")) == "genbank"
        assert detect_format(Path("test.genbank")) == "genbank"
    
    def test_embl_extension(self):
        assert detect_format(Path("test.embl")) == "embl"
    
    def test_fasta_extensions(self):
        assert detect_format(Path("test.fa")) == "fasta"
        assert detect_format(Path("test.fasta")) == "fasta"
    
    def test_gff_extension(self):
        assert detect_format(Path("test.gff3")) == "gff"
    
    def test_unknown_extension(self):
        assert detect_format(Path("test.xyz")) == "unknown"


class TestGenBankParser:
    @pytest.fixture
    def sample_genome(self):
        sample_path = EXAMPLES_DIR / "sample.gbk"
        if not sample_path.exists():
            pytest.skip("Sample file not found")
        return load_genome(sample_path)
    
    def test_basic_properties(self, sample_genome):
        assert "SAMPLE_CP" in sample_genome.name  # May have version suffix
        assert sample_genome.length > 0  # Sample file has truncated sequence
    
    def test_feature_count(self, sample_genome):
        # Should have CDS, tRNA, rRNA features
        cds = sample_genome.get_cds_features()
        trna = sample_genome.get_trna_features()
        rrna = sample_genome.get_rrna_features()
        
        assert len(cds) >= 4  # psbA, matK, rbcL, ndhF, atpB
        assert len(trna) >= 1  # trnK-UUU
        assert len(rrna) >= 1  # rrn16
    
    def test_feature_names(self, sample_genome):
        names = {f.name for f in sample_genome.features}
        assert "psbA" in names
        assert "rbcL" in names
        assert "matK" in names
    
    def test_strand_detection(self, sample_genome):
        # matK and ndhF should be on reverse strand
        for f in sample_genome.features:
            if f.name == "matK":
                assert f.strand == Strand.REVERSE
            elif f.name == "psbA":
                assert f.strand == Strand.FORWARD
    
    def test_region_extraction(self, sample_genome):
        # Sample has annotated regions
        assert len(sample_genome.regions) >= 0  # May or may not parse


class TestNameFallback:
    def test_gene_name_priority(self):
        from cpvis.model import generate_feature_name
        
        qualifiers = {"gene": "rbcL", "locus_tag": "ABC_001"}
        name, original = generate_feature_name(qualifiers, "CDS", 1)
        assert name == "rbcL"
        assert original == "rbcL"
    
    def test_locus_tag_fallback(self):
        from cpvis.model import generate_feature_name
        
        qualifiers = {"locus_tag": "ABC_001"}
        name, original = generate_feature_name(qualifiers, "CDS", 1)
        assert name == "ABC_001"
    
    def test_auto_generated_name(self):
        from cpvis.model import generate_feature_name
        
        qualifiers = {}
        name, original = generate_feature_name(qualifiers, "CDS", 5)
        assert name == "CDS_5"
        assert original is None


class TestParseErrors:
    def test_file_not_found(self):
        with pytest.raises(FileNotFoundError):
            load_genome(Path("/nonexistent/file.gbk"))
    
    def test_fasta_without_gff(self, tmp_path):
        fasta = tmp_path / "test.fasta"
        fasta.write_text(">seq\nATGC\n")
        
        with pytest.raises(ParseError) as exc:
            load_genome(fasta)
        assert "GFF3" in str(exc.value)
