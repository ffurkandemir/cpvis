"""
GenBank/GBK format parser using Biopython.
"""

import logging
import warnings
import re
from pathlib import Path
from typing import Optional

from Bio import SeqIO
from Bio.SeqFeature import SeqFeature

from ..model import (
    Feature,
    FeatureType,
    Genome,
    Region,
    RegionType,
    Strand,
    generate_feature_name,
)
from . import ParseError, ParseWarning

logger = logging.getLogger(__name__)


# Feature types to extract
FEATURE_TYPES_OF_INTEREST = {'CDS', 'tRNA', 'rRNA', 'gene', 'misc_feature'}

# Canonical rRNA normalization map
# Key: Normalized Canonical Name (used internally)
# Value: Set of regex patterns or synonyms
RRNA_MAP = {
    "rrn16": [r"16s", r"rrn16", r"rrs", r"16s_rRNA", r"16S ribosomal RNA"],
    "rrn23": [r"23s", r"rrn23", r"rrl", r"23s_rRNA", r"23S ribosomal RNA"],
    "rrn5":  [r"5s",  r"rrn5",  r"rrf", r"5s_rRNA",  r"5S ribosomal RNA"],
    "rrn4.5":[r"4\.5s", r"rrn4\.5", r"4\.5s_rRNA", r"4.5S ribosomal RNA"]
}

def _normalize_rrna_name(name: str) -> str:
    """Normalize rRNA name to canonical form."""
    name_lower = name.lower().strip()
    for canonical, patterns in RRNA_MAP.items():
        for pat in patterns:
            if re.search(pat, name_lower):
                return canonical
    return name


def parse_genbank(filepath: Path, strict: bool = False) -> Genome:
    """
    Parse a GenBank format file.
    
    Args:
        filepath: Path to GenBank file
        strict: If True, raise on warnings
    
    Returns:
        Parsed Genome object
    """
    try:
        records = list(SeqIO.parse(str(filepath), "genbank"))
    except Exception as e:
        raise ParseError(f"Failed to parse GenBank file: {e}")
    
    if not records:
        raise ParseError(f"No records found in GenBank file: {filepath}")
    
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
        raise ParseError(f"Empty sequence in GenBank file: {filepath}")
    
    # Parse features
    features = []
    regions = []
    feature_counts = {}
    
    # rRNA Stats counting
    rrna_counts = {k: 0 for k in RRNA_MAP.keys()}
    
    for bio_feature in record.features:
        result = _parse_feature(bio_feature, feature_counts, strict)
        if result is not None:
            if isinstance(result, Feature):
                features.append(result)
                # Count if canonical rRNA
                if result.feature_type == FeatureType.RRNA:
                    norm_name = result.name # _parse_feature normalizes it if we change logic there
                    # Re-check normalization just in case
                    canonical = _normalize_rrna_name(norm_name)
                    if canonical in rrna_counts:
                        rrna_counts[canonical] += 1
                        
            elif isinstance(result, Region):
                regions.append(result)
    
    # Try to extract regions from source or misc_feature
    if not regions:
        regions = _extract_regions_from_annotations(record.features)
    
    # Analyze rRNA stats for Anchoring
    anchor_available = False
    for k, count in rrna_counts.items():
        if count >= 2:
            anchor_available = True
            break
            
    # Build metadata
    metadata = {
        "source_format": "genbank",
        "source_file": str(filepath),
        "accession": record.id,
        "description": record.description,
        "rrna_stats": rrna_counts,
        "anchor_available": anchor_available
    }
    
    if record.annotations:
        if "organism" in record.annotations:
            metadata["organism"] = record.annotations["organism"]
        if "taxonomy" in record.annotations:
            metadata["taxonomy"] = record.annotations["taxonomy"]
    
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
    if anchor_available:
        logger.info(f"rRNA Anchor available (counts: {rrna_counts})")
    
    return genome


def _parse_feature(
    bio_feature: SeqFeature,
    feature_counts: dict,
    strict: bool
) -> Optional[Feature | Region]:
    """Parse a Biopython SeqFeature into our Feature or Region model."""
    feature_type_str = bio_feature.type
    
    # Check if this is a region annotation
    region = _check_for_region(bio_feature)
    if region:
        return region
    
    # Skip feature types we don't visualize
    if feature_type_str not in FEATURE_TYPES_OF_INTEREST:
        return None
    
    # Skip 'gene' features if we have CDS? 
    # Logic: usually we prefer CDS/tRNA/rRNA over 'gene'
    if feature_type_str == 'gene':
        pass 
    
    try:
        location = bio_feature.location
        is_split = False
        parts = []
        
        if hasattr(location, 'parts') and len(location.parts) > 1:
            is_split = True
            for part in location.parts:
                parts.append({
                    'start': int(part.start),
                    'end': int(part.end),
                    'strand': part.strand if part.strand is not None else 0,
                })
            start = int(location.start)
            end = int(location.end)
            strand_int = location.strand if location.strand is not None else 0
        else:
            start = int(location.start)
            end = int(location.end)
            strand_int = location.strand if location.strand is not None else 0
            
    except Exception as e:
        msg = f"Could not parse location for {feature_type_str}: {e}"
        if strict:
            raise ParseError(msg)
        logger.warning(msg)
        return None
    
    qualifiers = {k: v for k, v in bio_feature.qualifiers.items()}
    
    # Initial name generation
    if feature_type_str not in feature_counts:
        feature_counts[feature_type_str] = 0
    feature_counts[feature_type_str] += 1
    
    name, original_name = generate_feature_name(
        qualifiers,
        feature_type_str,
        feature_counts[feature_type_str]
    )
    
    # Strict Normalization for rRNAs
    if feature_type_str == 'rRNA':
        # Check all possible sources for name info
        candidates = [name, original_name]
        candidates.extend(qualifiers.get('product', []))
        candidates.extend(qualifiers.get('gene', []))
        candidates.extend(qualifiers.get('note', []))
        
        normalized = None
        for cand in candidates:
            if cand:
                norm = _normalize_rrna_name(cand)
                if norm != cand: # Found a mapping
                    normalized = norm
                    break
        
        if normalized:
            name = normalized
            # If normalized, it might be a canonical key.
            # But generate_feature_name might have added index?
            # We want canonical names for matching.
    
    # Check trans-splicing
    is_trans_spliced = name.lower() in ('rps12', 'rps12a', 'rps12b', 'rps12_3end', 'rps12_5end')
    
    if is_split:
        qualifiers['_is_split'] = True
        qualifiers['_parts'] = parts
        qualifiers['_is_trans_spliced'] = is_trans_spliced
    
    feature = Feature(
        start=start,
        end=end,
        strand=Strand.from_int(strand_int),
        feature_type=FeatureType.from_string(feature_type_str),
        name=name,
        qualifiers=qualifiers,
        original_name=original_name,
    )
    
    return feature


def _check_for_region(bio_feature: SeqFeature) -> Optional[Region]:
    qualifiers = bio_feature.qualifiers
    
    notes = qualifiers.get("note", [])
    if isinstance(notes, str): notes = [notes]
    
    labels = qualifiers.get("label", [])
    if isinstance(labels, str): labels = [labels]
    
    all_text = " ".join(notes + labels).upper()
    
    region_type = None
    if "LSC" in all_text or "LARGE SINGLE COPY" in all_text:
        region_type = RegionType.LSC
    elif "SSC" in all_text or "SMALL SINGLE COPY" in all_text:
        region_type = RegionType.SSC
    elif "IRA" in all_text or "IR-A" in all_text or "IR_A" in all_text:
        region_type = RegionType.IRA
    elif "IRB" in all_text or "IR-B" in all_text or "IR_B" in all_text:
        region_type = RegionType.IRB
    
    if region_type is None:
        return None
    
    try:
        location = bio_feature.location
        start = int(location.start)
        end = int(location.end)
        return Region(region_type=region_type, start=start, end=end)
    except Exception:
        return None


def _extract_regions_from_annotations(features: list) -> list[Region]:
    regions = []
    for feature in features:
        if feature.type in ("source", "misc_feature"):
            region = _check_for_region(feature)
            if region:
                regions.append(region)
    return regions
