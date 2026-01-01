"""
Test batch processing functionality.
"""

import tempfile
import shutil
from pathlib import Path


def test_batch_directory_processing():
    """Test batch processing of directory with multiple GenBank files."""
    from cpvis.batch import BatchProcessor
    
    # Create temp directory with mock files
    with tempfile.TemporaryDirectory() as tmpdir:
        test_dir = Path(tmpdir) / "test_genomes"
        test_dir.mkdir()
        
        # Copy example files
        examples_dir = Path(__file__).parent.parent / "examples" / "genomes"
        if examples_dir.exists():
            for gbk_file in list(examples_dir.glob("*.gbk"))[:3]:
                shutil.copy(gbk_file, test_dir)
        
        # Create processor
        output_dir = Path(tmpdir) / "outputs"
        processor = BatchProcessor(
            output_dir=output_dir,
            jobs=2,
            timeout=30,
            ir_mode="auto"
        )
        
        # Add files
        processor.add_from_directory(test_dir, recursive=False)
        
        assert len(processor.inputs) > 0, "Should find at least one file"
        
        # Run processing
        if len(processor.inputs) > 0:
            results = processor.run()
            
            # Check that batch report was created
            report_file = output_dir / "reports" / "batch_report.md"
            assert report_file.exists(), "Batch report should be created"
            
            # Check report contents
            report_text = report_file.read_text()
            assert "cpvis Batch Report" in report_text
            assert "Total genomes" in report_text
            assert "Summary Table" in report_text


def test_accession_list_parsing():
    """Test parsing accession list from text file."""
    from cpvis.batch import BatchProcessor
    
    with tempfile.TemporaryDirectory() as tmpdir:
        # Create accession list file
        acc_file = Path(tmpdir) / "accessions.txt"
        acc_file.write_text("# Test accessions\nNC_000932\nNC_001320\n# Comment\nNC_005353\n")
        
        output_dir = Path(tmpdir) / "outputs"
        processor = BatchProcessor(
            output_dir=output_dir,
            jobs=1,
            timeout=30,
            ir_mode="auto"
        )
        
        processor.add_from_list(acc_file)
        
        # Should parse 3 accessions (ignoring comments and empty lines)
        assert len(processor.inputs) == 3
        assert processor.inputs[0] == ('accession', 'NC_000932')
        assert processor.inputs[1] == ('accession', 'NC_001320')
        assert processor.inputs[2] == ('accession', 'NC_005353')


def test_batch_report_determinism():
    """Test that batch report is deterministic (same input -> same order)."""
    from cpvis.batch import BatchProcessor, BatchResult
    
    with tempfile.TemporaryDirectory() as tmpdir:
        output_dir = Path(tmpdir) / "outputs"
        processor = BatchProcessor(
            output_dir=output_dir,
            jobs=1,
            timeout=30,
            ir_mode="auto"
        )
        
        # Create mock results
        results = [
            BatchResult(input_source="genome_c.gbk", accession="NC_003", status="success"),
            BatchResult(input_source="genome_a.gbk", accession="NC_001", status="success"),
            BatchResult(input_source="genome_b.gbk", accession="NC_002", status="success"),
        ]
        
        # Generate report
        processor._generate_batch_report(results)
        
        report_file = output_dir / "reports" / "batch_report.md"
        assert report_file.exists()
        
        report_text = report_file.read_text()
        lines = [l for l in report_text.split('\n') if 'genome_' in l]
        
        # Check that results are sorted (deterministic)
        assert 'genome_a.gbk' in lines[0]
        assert 'genome_b.gbk' in lines[1]
        assert 'genome_c.gbk' in lines[2]


if __name__ == "__main__":
    test_batch_directory_processing()
    test_accession_list_parsing()
    test_batch_report_determinism()
    print("✓ All batch tests passed")
