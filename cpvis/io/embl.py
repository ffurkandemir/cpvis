"""
EMBL format parser using Biopython.
"""

import logging
from pathlib import Path

from Bio import SeqIO

from ..model import (
    Feature,
    FeatureType,
    Genome,
    Region,
    Strand,
    generate_feature_name,
)
from . import ParseError
from .genbank import (
    FEATURE_TYPES_OF_INTEREST,
    _check_for_region,
    _extract_regions_from_annotations,
)

logger = logging.getLogger(__name__)


def parse_embl(filepath: Path, strict: bool = False) -> Genome:
    """
    Parse an EMBL format file.
    
    Uses similar logic to GenBank parser since Biopython
    provides a unified interface.
    
    Args:
        filepath: Path to EMBL file
        strict: If True, raise on warnings
    
    Returns:
        Parsed Genome object
    """
    try:
        records = list(SeqIO.parse(str(filepath), "embl"))
    except Exception as e:
        raise ParseError(f"Failed to parse EMBL file: {e}")
    
    if not records:
        raise ParseError(f"No records found in EMBL file: {filepath}")
    
    if len(records) > 1:
        msg = f"Multiple records found in {filepath}, using first record only"
        if strict:
            raise ParseError(msg)
        logger.warning(msg)
    
    record = records[0]
    
    # Extract basic info
    name = record.id or record.name or filepath.stem
    length = len(record.seq)
    sequence = str(record.seq) if record.seq else None
    
    if length == 0:
        raise ParseError(f"Empty sequence in EMBL file: {filepath}")
    
    # Parse features
    features = []
    regions = []
    feature_counts = {}
    
    for bio_feature in record.features:
        feature_type_str = bio_feature.type
        
        # Check for region
        region = _check_for_region(bio_feature)
        if region:
            regions.append(region)
            continue
        
        # Skip unwanted feature types
        if feature_type_str not in FEATURE_TYPES_OF_INTEREST:
            continue
        
        # Parse location
        try:
            location = bio_feature.location
            start = int(location.start)
            end = int(location.end)
            strand_int = location.strand if location.strand is not None else 0
        except Exception as e:
            logger.warning(f"Could not parse location for {feature_type_str}: {e}")
            continue
        
        # Get qualifiers
        qualifiers = {k: v for k, v in bio_feature.qualifiers.items()}
        
        # Generate name
        if feature_type_str not in feature_counts:
            feature_counts[feature_type_str] = 0
        feature_counts[feature_type_str] += 1
        
        name_str, original_name = generate_feature_name(
            qualifiers,
            feature_type_str,
            feature_counts[feature_type_str]
        )
        
        feature = Feature(
            start=start,
            end=end,
            strand=Strand.from_int(strand_int),
            feature_type=FeatureType.from_string(feature_type_str),
            name=name_str,
            qualifiers=qualifiers,
            original_name=original_name,
        )
        features.append(feature)
    
    # Try to extract regions if not found
    if not regions:
        regions = _extract_regions_from_annotations(record.features)
    
    # Build metadata
    metadata = {
        "source_format": "embl",
        "source_file": str(filepath),
        "accession": record.id,
        "description": record.description,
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
        f"Parsed {filepath.name}: {length:,} bp, "
        f"{len(features)} features, {len(regions)} regions"
    )
    
    return genome
