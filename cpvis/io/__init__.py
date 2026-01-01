"""
Input/Output module for parsing genome files.

Supports:
- GenBank (.gb, .gbk)
- EMBL (.embl)
- FASTA + GFF3 (.fa/.fasta + .gff/.gff3)
"""

import logging
from pathlib import Path
from typing import Optional

from ..model import Genome

logger = logging.getLogger(__name__)


class ParseError(Exception):
    """Exception raised when parsing fails."""
    pass


class ParseWarning(UserWarning):
    """Warning for non-fatal parsing issues."""
    pass


def detect_format(filepath: Path) -> str:
    """
    Detect file format from extension.
    
    Returns:
        Format string: 'genbank', 'embl', 'fasta', or 'unknown'
    """
    suffix = filepath.suffix.lower()
    
    if suffix in ('.gb', '.gbk', '.genbank'):
        return 'genbank'
    elif suffix in ('.embl', '.emb'):
        return 'embl'
    elif suffix in ('.fa', '.fasta', '.fna'):
        return 'fasta'
    elif suffix in ('.gff', '.gff3'):
        return 'gff'
    else:
        return 'unknown'


def load_genome(
    filepath: str | Path,
    gff_path: Optional[str | Path] = None,
    strict: bool = False
) -> Genome:
    """
    Load a genome from file with automatic format detection.
    
    Args:
        filepath: Path to genome file (GenBank, EMBL, or FASTA)
        gff_path: Optional path to GFF3 file (required if filepath is FASTA)
        strict: If True, raise exceptions on warnings; if False, log and continue
    
    Returns:
        Parsed Genome object
    
    Raises:
        ParseError: If file cannot be parsed
        FileNotFoundError: If file does not exist
    """
    filepath = Path(filepath)
    
    if not filepath.exists():
        raise FileNotFoundError(f"File not found: {filepath}")
    
    format_type = detect_format(filepath)
    
    if format_type == 'genbank':
        from .genbank import parse_genbank
        return parse_genbank(filepath, strict=strict)
    
    elif format_type == 'embl':
        from .embl import parse_embl
        return parse_embl(filepath, strict=strict)
    
    elif format_type == 'fasta':
        if gff_path is None:
            raise ParseError(
                f"FASTA file requires a GFF3 annotation file. "
                f"Use --gff option to specify GFF3 file."
            )
        from .gff import parse_fasta_gff
        return parse_fasta_gff(filepath, Path(gff_path), strict=strict)
    
    elif format_type == 'gff':
        raise ParseError(
            f"GFF file provided as main input. "
            f"Please provide a FASTA file as main input and GFF with --gff option."
        )
    
    else:
        # Try GenBank as default
        logger.warning(
            f"Unknown file extension '{filepath.suffix}', trying GenBank format"
        )
        try:
            from .genbank import parse_genbank
            return parse_genbank(filepath, strict=strict)
        except Exception as e:
            raise ParseError(
                f"Could not parse file '{filepath}'. "
                f"Supported formats: GenBank (.gb, .gbk), EMBL (.embl), "
                f"FASTA+GFF3 (.fa/.fasta + .gff/.gff3). Error: {e}"
            )
