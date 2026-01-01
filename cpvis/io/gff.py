"""
FASTA + GFF3 format parser.
"""

import logging
import re
from pathlib import Path
from typing import Optional

from Bio import SeqIO

from ..model import (
    Feature,
    FeatureType,
    Genome,
    Region,
    RegionType,
    Strand,
    generate_feature_name,
)
from . import ParseError

logger = logging.getLogger(__name__)


# GFF3 feature types to extract
GFF_FEATURE_TYPES = {
    'cds': FeatureType.CDS,
    'mrna': FeatureType.CDS,  # Some annotations use mRNA
    'trna': FeatureType.TRNA,
    'rrna': FeatureType.RRNA,
    'gene': FeatureType.GENE,
    'exon': FeatureType.EXON,
}


def parse_fasta_gff(
    fasta_path: Path,
    gff_path: Path,
    strict: bool = False
) -> Genome:
    """
    Parse a FASTA file with GFF3 annotations.
    
    Args:
        fasta_path: Path to FASTA sequence file
        gff_path: Path to GFF3 annotation file
        strict: If True, raise on warnings
    
    Returns:
        Parsed Genome object
    """
    # Parse FASTA
    if not fasta_path.exists():
        raise ParseError(f"FASTA file not found: {fasta_path}")
    if not gff_path.exists():
        raise ParseError(f"GFF3 file not found: {gff_path}")
    
    try:
        fasta_records = list(SeqIO.parse(str(fasta_path), "fasta"))
    except Exception as e:
        raise ParseError(f"Failed to parse FASTA file: {e}")
    
    if not fasta_records:
        raise ParseError(f"No sequences found in FASTA file: {fasta_path}")
    
    if len(fasta_records) > 1:
        msg = f"Multiple sequences in {fasta_path}, using first sequence"
        if strict:
            raise ParseError(msg)
        logger.warning(msg)
    
    fasta_record = fasta_records[0]
    name = fasta_record.id or fasta_path.stem
    length = len(fasta_record.seq)
    sequence = str(fasta_record.seq)
    
    if length == 0:
        raise ParseError(f"Empty sequence in FASTA file: {fasta_path}")
    
    # Parse GFF3
    features, regions = _parse_gff3(gff_path, strict)
    
    # Build metadata
    metadata = {
        "source_format": "fasta+gff3",
        "source_file": str(fasta_path),
        "gff_file": str(gff_path),
    }
    
    genome = Genome(
        name=name,
        length=length,
        features=features,
        regions=regions,
        sequence=sequence,
        metadata=metadata,
    )
    
    logger.info(
        f"Parsed {fasta_path.name} + {gff_path.name}: {length:,} bp, "
        f"{len(features)} features, {len(regions)} regions"
    )
    
    return genome


def _parse_gff3(gff_path: Path, strict: bool = False) -> tuple[list[Feature], list[Region]]:
    """
    Parse a GFF3 file.
    
    GFF3 format:
    seqid, source, type, start, end, score, strand, phase, attributes
    
    Returns:
        Tuple of (features, regions)
    """
    features = []
    regions = []
    feature_counts = {}
    
    with open(gff_path, 'r') as f:
        for line_num, line in enumerate(f, 1):
            line = line.strip()
            
            # Skip empty lines and comments
            if not line or line.startswith('#'):
                continue
            
            # Skip FASTA section if present
            if line.startswith('>'):
                break
            
            try:
                parts = line.split('\t')
                if len(parts) < 9:
                    logger.warning(f"Line {line_num}: Invalid GFF3 format, skipping")
                    continue
                
                seqid, source, feat_type, start, end, score, strand, phase, attributes = parts[:9]
                
                # Parse coordinates (GFF3 is 1-based, inclusive)
                start = int(start) - 1  # Convert to 0-based
                end = int(end)  # Keep as exclusive
                
                # Parse strand
                if strand == '+':
                    strand_val = Strand.FORWARD
                elif strand == '-':
                    strand_val = Strand.REVERSE
                else:
                    strand_val = Strand.UNKNOWN
                
                # Parse attributes
                qualifiers = _parse_gff3_attributes(attributes)
                
                # Check for region
                region = _check_gff_region(feat_type, qualifiers, start, end)
                if region:
                    regions.append(region)
                    continue
                
                # Map feature type
                feat_type_lower = feat_type.lower()
                if feat_type_lower not in GFF_FEATURE_TYPES:
                    continue
                
                feature_type = GFF_FEATURE_TYPES[feat_type_lower]
                
                # Generate name
                if feat_type_lower not in feature_counts:
                    feature_counts[feat_type_lower] = 0
                feature_counts[feat_type_lower] += 1
                
                name, original_name = generate_feature_name(
                    qualifiers,
                    feat_type,
                    feature_counts[feat_type_lower]
                )
                
                feature = Feature(
                    start=start,
                    end=end,
                    strand=strand_val,
                    feature_type=feature_type,
                    name=name,
                    qualifiers=qualifiers,
                    original_name=original_name,
                )
                features.append(feature)
                
            except Exception as e:
                msg = f"Line {line_num}: Error parsing GFF3: {e}"
                if strict:
                    raise ParseError(msg)
                logger.warning(msg)
    
    return features, regions


def _parse_gff3_attributes(attr_string: str) -> dict:
    """
    Parse GFF3 attribute string.
    
    Format: key1=value1;key2=value2;...
    Values may be URL-encoded.
    """
    qualifiers = {}
    
    if not attr_string or attr_string == '.':
        return qualifiers
    
    for pair in attr_string.split(';'):
        if '=' not in pair:
            continue
        key, value = pair.split('=', 1)
        key = key.strip()
        value = value.strip()
        
        # URL decode common characters
        value = value.replace('%20', ' ')
        value = value.replace('%2C', ',')
        value = value.replace('%3B', ';')
        value = value.replace('%3D', '=')
        value = value.replace('%26', '&')
        
        # Map GFF3 attribute names to GenBank-style
        key_mapping = {
            'Name': 'gene',
            'ID': 'locus_tag',
            'gene': 'gene',
            'product': 'product',
            'locus_tag': 'locus_tag',
        }
        
        mapped_key = key_mapping.get(key, key)
        qualifiers[mapped_key] = value
    
    return qualifiers


def _check_gff_region(
    feat_type: str,
    qualifiers: dict,
    start: int,
    end: int
) -> Optional[Region]:
    """
    Check if a GFF3 feature represents a plastome region.
    """
    # Check feature type and attributes
    all_text = f"{feat_type} {qualifiers.get('Name', '')} {qualifiers.get('note', '')}".upper()
    
    region_type = None
    
    if 'LSC' in all_text or 'LARGE SINGLE COPY' in all_text:
        region_type = RegionType.LSC
    elif 'SSC' in all_text or 'SMALL SINGLE COPY' in all_text:
        region_type = RegionType.SSC
    elif 'IRA' in all_text or 'IR-A' in all_text or 'IR_A' in all_text:
        region_type = RegionType.IRA
    elif 'IRB' in all_text or 'IR-B' in all_text or 'IR_B' in all_text:
        region_type = RegionType.IRB
    
    if region_type is None:
        return None
    
    return Region(
        region_type=region_type,
        start=start,
        end=end,
    )
