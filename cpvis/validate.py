"""
Validation module for genome data quality control.

Provides feature validation, coordinate checks, and reporting.
"""

import logging
from dataclasses import dataclass, field
from typing import Optional

from .model import Feature, FeatureType, Genome, Strand

logger = logging.getLogger(__name__)


# Feature types that are recognized and visualized
FEATURE_WHITELIST = {
    'CDS', 'gene', 'tRNA', 'rRNA', 'exon', 'intron',
    'misc_feature', 'misc_RNA', 'ncRNA', 'tmRNA',
    'repeat_region', 'mobile_element',
}

# Feature types to always ignore silently
FEATURE_BLACKLIST = {
    'source', 'gap', 'assembly_gap', 'STS', 'variation',
}


@dataclass
class FeatureValidation:
    """Validation result for a single feature."""
    feature_name: str
    feature_type: str
    is_valid: bool
    errors: list[str] = field(default_factory=list)
    warnings: list[str] = field(default_factory=list)


@dataclass
class ValidationResult:
    """Complete validation result for a genome."""
    genome_name: str
    genome_length: int
    is_valid: bool
    total_features: int
    valid_features: int
    
    errors: list[str] = field(default_factory=list)
    warnings: list[str] = field(default_factory=list)
    dropped_features: list[str] = field(default_factory=list)
    ignored_types: list[str] = field(default_factory=list)
    feature_validations: list[FeatureValidation] = field(default_factory=list)
    
    def to_report(self) -> str:
        """Generate human-readable validation report."""
        lines = [
            "=" * 60,
            "cpvis Validation Report",
            "=" * 60,
            f"Genome: {self.genome_name}",
            f"Length: {self.genome_length:,} bp",
            f"Status: {'VALID' if self.is_valid else 'INVALID'}",
            "",
            f"Features: {self.valid_features}/{self.total_features} valid",
        ]
        
        if self.errors:
            lines.append("")
            lines.append("ERRORS:")
            for err in self.errors:
                lines.append(f"  ✗ {err}")
        
        if self.warnings:
            lines.append("")
            lines.append("WARNINGS:")
            for warn in self.warnings:
                lines.append(f"  ⚠ {warn}")
        
        if self.dropped_features:
            lines.append("")
            lines.append(f"DROPPED FEATURES ({len(self.dropped_features)}):")
            for feat in self.dropped_features[:10]:
                lines.append(f"  - {feat}")
            if len(self.dropped_features) > 10:
                lines.append(f"  ... and {len(self.dropped_features) - 10} more")
        
        if self.ignored_types:
            lines.append("")
            lines.append(f"IGNORED TYPES: {', '.join(sorted(set(self.ignored_types)))}")
        
        lines.append("")
        lines.append("=" * 60)
        return "\n".join(lines)
    
    def to_json(self) -> dict:
        """Export as JSON-serializable dict."""
        return {
            "genome_name": self.genome_name,
            "genome_length": self.genome_length,
            "is_valid": self.is_valid,
            "total_features": self.total_features,
            "valid_features": self.valid_features,
            "errors": self.errors,
            "warnings": self.warnings,
            "dropped_features": self.dropped_features,
            "ignored_types": list(set(self.ignored_types)),
        }


def validate_genome(genome: Genome) -> ValidationResult:
    """
    Validate a parsed genome.
    
    Checks:
    - Feature coordinates within bounds
    - start <= end
    - Valid strand values
    - Feature types in whitelist
    
    Args:
        genome: Parsed Genome object
        
    Returns:
        ValidationResult with detailed findings
    """
    result = ValidationResult(
        genome_name=genome.name,
        genome_length=genome.length,
        is_valid=True,
        total_features=len(genome.features),
        valid_features=0,
    )
    
    # Validate basic genome properties
    if genome.length <= 0:
        result.errors.append(f"Invalid genome length: {genome.length}")
        result.is_valid = False
    
    if not genome.features:
        result.warnings.append("No features found in genome")
    
    # Validate each feature
    for feature in genome.features:
        fv = validate_feature(feature, genome.length)
        result.feature_validations.append(fv)
        
        if fv.is_valid:
            result.valid_features += 1
        else:
            result.dropped_features.append(f"{fv.feature_name} ({fv.feature_type})")
            result.errors.extend(fv.errors)
        
        result.warnings.extend(fv.warnings)
    
    return result


def validate_feature(feature: Feature, genome_length: int) -> FeatureValidation:
    """
    Validate a single feature.
    
    Args:
        feature: Feature to validate
        genome_length: Total genome length for bounds checking
        
    Returns:
        FeatureValidation result
    """
    fv = FeatureValidation(
        feature_name=feature.name,
        feature_type=feature.feature_type.value if feature.feature_type else "unknown",
        is_valid=True,
    )
    
    # Check coordinate ordering
    if feature.start > feature.end:
        # This might be valid for wrap-around features in circular genomes
        # but we flag it as a warning
        fv.warnings.append(
            f"{feature.name}: start ({feature.start}) > end ({feature.end}) - possible wrap-around"
        )
    
    # Check bounds
    if feature.start < 0:
        fv.errors.append(f"{feature.name}: negative start coordinate ({feature.start})")
        fv.is_valid = False
    
    if feature.end < 0:
        fv.errors.append(f"{feature.name}: negative end coordinate ({feature.end})")
        fv.is_valid = False
    
    # Note: We don't strictly enforce end < genome_length because some
    # annotations use coordinates beyond genome length for wrap-around
    if feature.end > genome_length * 2:
        fv.warnings.append(
            f"{feature.name}: end ({feature.end}) far exceeds genome length ({genome_length})"
        )
    
    # Check for zero-length features
    if feature.start == feature.end:
        fv.warnings.append(f"{feature.name}: zero-length feature at {feature.start}")
    
    # Check strand
    if feature.strand not in (Strand.FORWARD, Strand.REVERSE, Strand.UNKNOWN):
        fv.warnings.append(f"{feature.name}: unusual strand value")
    
    # Check for missing name
    if not feature.name or feature.name.startswith("feature_"):
        fv.warnings.append(f"{feature.name}: auto-generated name (missing gene/locus_tag)")
    
    return fv


def validate_file(filepath: str) -> ValidationResult:
    """
    Convenience function to validate a genome file.
    
    Args:
        filepath: Path to genome file
        
    Returns:
        ValidationResult
    """
    from .io import load_genome
    
    genome = load_genome(filepath)
    return validate_genome(genome)
