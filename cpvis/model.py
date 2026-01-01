"""
Data models for chloroplast genome features and regions.
"""

from dataclasses import dataclass, field
from enum import Enum
from typing import Optional


class Strand(Enum):
    """Strand direction for features."""
    FORWARD = 1
    REVERSE = -1
    UNKNOWN = 0

    @classmethod
    def from_int(cls, value: int) -> "Strand":
        """Convert integer to Strand."""
        if value == 1:
            return cls.FORWARD
        elif value == -1:
            return cls.REVERSE
        return cls.UNKNOWN


class FeatureType(Enum):
    """Types of genomic features."""
    CDS = "CDS"
    TRNA = "tRNA"
    RRNA = "rRNA"
    MISC = "misc_feature"
    GENE = "gene"
    INTRON = "intron"
    EXON = "exon"
    OTHER = "other"

    @classmethod
    def from_string(cls, value: str) -> "FeatureType":
        """Convert string to FeatureType."""
        normalized = value.lower().replace("_", "").replace("-", "")
        mapping = {
            "cds": cls.CDS,
            "trna": cls.TRNA,
            "rrna": cls.RRNA,
            "miscfeature": cls.MISC,
            "gene": cls.GENE,
            "intron": cls.INTRON,
            "exon": cls.EXON,
        }
        return mapping.get(normalized, cls.OTHER)


class RegionType(Enum):
    """Plastome structural regions."""
    LSC = "LSC"  # Large Single Copy
    SSC = "SSC"  # Small Single Copy
    IRA = "IRa"  # Inverted Repeat a
    IRB = "IRb"  # Inverted Repeat b


@dataclass
class Feature:
    """
    Represents a genomic feature (gene, tRNA, rRNA, etc.).
    
    Attributes:
        start: Start position (0-based, inclusive)
        end: End position (0-based, exclusive)
        strand: Strand direction
        feature_type: Type of feature
        name: Display name (gene name, locus_tag, or auto-generated)
        qualifiers: Additional annotation qualifiers
        original_name: Original name from annotation (before fallback)
    """
    start: int
    end: int
    strand: Strand
    feature_type: FeatureType
    name: str
    qualifiers: dict = field(default_factory=dict)
    original_name: Optional[str] = None

    @property
    def length(self) -> int:
        """Feature length in base pairs."""
        return self.end - self.start

    @property
    def midpoint(self) -> int:
        """Midpoint position for label placement."""
        return (self.start + self.end) // 2

    def __post_init__(self):
        """Validate feature coordinates."""
        if self.start < 0:
            raise ValueError(f"Start position cannot be negative: {self.start}")
        if self.end < self.start:
            raise ValueError(f"End ({self.end}) cannot be less than start ({self.start})")


@dataclass
class Region:
    """
    Represents a plastome structural region (LSC, SSC, IR).
    
    Attributes:
        region_type: Type of region
        start: Start position (0-based)
        end: End position (0-based, exclusive)
    """
    region_type: RegionType
    start: int
    end: int

    @property
    def length(self) -> int:
        """Region length in base pairs. Valid for linear coords (end >= start)."""
        return self.end - self.start


@dataclass
class Genome:
    """
    Represents a complete chloroplast genome.
    
    Attributes:
        name: Genome/accession name
        length: Total sequence length
        features: List of annotated features
        regions: List of structural regions (LSC, SSC, IR)
        sequence: Optional sequence string for GC calculation
        metadata: Additional metadata from source file
    """
    name: str
    length: int
    features: list[Feature] = field(default_factory=list)
    regions: list[Region] = field(default_factory=list)
    sequence: Optional[str] = None
    metadata: dict = field(default_factory=dict)

    def get_features_by_type(self, feature_type: FeatureType) -> list[Feature]:
        """Get all features of a specific type."""
        return [f for f in self.features if f.feature_type == feature_type]

    def get_cds_features(self) -> list[Feature]:
        """Get all CDS features."""
        return self.get_features_by_type(FeatureType.CDS)

    def get_trna_features(self) -> list[Feature]:
        """Get all tRNA features."""
        return self.get_features_by_type(FeatureType.TRNA)

    def get_rrna_features(self) -> list[Feature]:
        """Get all rRNA features."""
        return self.get_features_by_type(FeatureType.RRNA)

    def get_region(self, region_type: RegionType) -> Optional[Region]:
        """Get a specific structural region."""
        for region in self.regions:
            if region.region_type == region_type:
                return region
        return None

    def has_ir_annotation(self) -> bool:
        """Check if IR regions are annotated."""
        return any(
            r.region_type in (RegionType.IRA, RegionType.IRB)
            for r in self.regions
        )


def generate_feature_name(
    qualifiers: dict,
    feature_type: str,
    index: int
) -> tuple[str, Optional[str]]:
    """
    Generate a feature name with fallback logic.
    
    Priority: gene > locus_tag > product > feature_id > auto-generated
    
    Args:
        qualifiers: Feature qualifiers dict
        feature_type: Type of feature for auto-naming
        index: Index for auto-generated name
    
    Returns:
        Tuple of (display_name, original_name or None if auto-generated)
    """
    # Try gene name first
    if "gene" in qualifiers:
        gene = qualifiers["gene"]
        if isinstance(gene, list):
            gene = gene[0]
        return (gene, gene)
    
    # Try locus_tag
    if "locus_tag" in qualifiers:
        locus = qualifiers["locus_tag"]
        if isinstance(locus, list):
            locus = locus[0]
        return (locus, locus)
    
    # Try product (for some annotations)
    if "product" in qualifiers:
        product = qualifiers["product"]
        if isinstance(product, list):
            product = product[0]
        # Shorten long product names
        if len(product) > 20:
            product = product[:17] + "..."
        return (product, product)
    
    # Auto-generate name
    auto_name = f"{feature_type}_{index}"
    return (auto_name, None)
