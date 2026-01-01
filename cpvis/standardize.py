"""
Origin standardization and rotation for plastome visualization.

Implements genome-agnostic algorithms to produce standard plastome maps:
- LSC at top (12 o'clock position, ~0 degrees)
- SSC at bottom (6 o'clock position, ~180 degrees)
- IRa on right side (~90 degrees)
- IRb on left side (~270 degrees)

The canonical region order is: LSC -> IRb -> SSC -> IRa (clockwise traversal).
"""

import math
from dataclasses import dataclass
from enum import Enum
from typing import Optional, Tuple, List

from .plastome import circular_length, BoundaryReport, RegionStatus


class LabelMode(Enum):
    """Label density modes."""
    COMPACT = "compact"  # Reduced labels, priority-based
    FULL = "full"        # All whitelisted labels shown


class GCTrackStyle(Enum):
    """GC content track styles."""
    LINE = "line"   # Line graph (default, existing behavior)
    FILL = "fill"   # Filled area graph


class CenterLabelMode(Enum):
    """Center label content modes."""
    ORGANISM = "organism"     # Show organism name only
    ACCESSION = "accession"   # Show accession only
    BOTH = "both"             # Show both organism and accession


@dataclass
class RegionCoordinates:
    """Coordinates for a single plastome region."""
    name: str           # LSC, SSC, IRa, IRb
    start: int
    end: int
    length: int
    
    @property
    def midpoint(self) -> int:
        """Calculate midpoint, handling wrap-around."""
        if self.start <= self.end:
            return (self.start + self.end) // 2
        else:
            # Wrap-around case
            return (self.start + self.length // 2) % (self.start + self.length)


@dataclass
class StandardizationResult:
    """Result of origin standardization."""
    origin_standardized: bool
    rotation_offset_bp: int          # Offset in base pairs
    rotation_offset_degrees: float   # Offset in degrees
    region_order: str                # e.g., "LSC,IRb,SSC,IRa"
    ir_swapped: bool                 # Whether IRa/IRb were swapped
    
    # Raw coordinates (before standardization)
    lsc_start_raw: Optional[int] = None
    lsc_end_raw: Optional[int] = None
    ssc_start_raw: Optional[int] = None
    ssc_end_raw: Optional[int] = None
    ira_start_raw: Optional[int] = None
    ira_end_raw: Optional[int] = None
    irb_start_raw: Optional[int] = None
    irb_end_raw: Optional[int] = None
    
    # Standardized coordinates (after rotation)
    lsc_start_std: Optional[int] = None
    lsc_end_std: Optional[int] = None
    ssc_start_std: Optional[int] = None
    ssc_end_std: Optional[int] = None
    ira_start_std: Optional[int] = None
    ira_end_std: Optional[int] = None
    irb_start_std: Optional[int] = None
    irb_end_std: Optional[int] = None


def calculate_rotation_offset(
    genome_length: int,
    lsc_start: Optional[int],
    lsc_end: Optional[int],
    ssc_start: Optional[int],
    ssc_end: Optional[int],
    ira_start: Optional[int],
    ira_end: Optional[int],
    irb_start: Optional[int],
    irb_end: Optional[int],
) -> StandardizationResult:
    """
    Calculate rotation offset to standardize plastome visualization.
    
    Goal: Position regions so that:
    - LSC center is at 12 o'clock (0 degrees in SVG coordinate system)
    - SSC center is at 6 o'clock (180 degrees)
    - IRb is on left side (~270 degrees)
    - IRa is on right side (~90 degrees)
    
    The algorithm:
    1. Determine current region order by traversing from position 0
    2. Calculate LSC midpoint
    3. Compute rotation needed to place LSC center at top
    4. Determine if IR labels need swapping to match canonical order
    
    Args:
        genome_length: Total genome length in bp
        lsc_start, lsc_end: LSC region coordinates
        ssc_start, ssc_end: SSC region coordinates
        ira_start, ira_end: IRa region coordinates
        irb_start, irb_end: IRb region coordinates
    
    Returns:
        StandardizationResult with rotation offset and region order info
    """
    # Check if we have valid coordinates
    has_regions = all([
        lsc_start is not None, lsc_end is not None,
        ssc_start is not None, ssc_end is not None,
        ira_start is not None, ira_end is not None,
        irb_start is not None, irb_end is not None,
    ])
    
    if not has_regions or genome_length <= 0:
        return StandardizationResult(
            origin_standardized=False,
            rotation_offset_bp=0,
            rotation_offset_degrees=0.0,
            region_order="unknown",
            ir_swapped=False,
        )
    
    # Store raw coordinates
    result = StandardizationResult(
        origin_standardized=True,
        rotation_offset_bp=0,
        rotation_offset_degrees=0.0,
        region_order="",
        ir_swapped=False,
        lsc_start_raw=lsc_start,
        lsc_end_raw=lsc_end,
        ssc_start_raw=ssc_start,
        ssc_end_raw=ssc_end,
        ira_start_raw=ira_start,
        ira_end_raw=ira_end,
        irb_start_raw=irb_start,
        irb_end_raw=irb_end,
    )
    
    # Calculate region lengths
    lsc_len = circular_length(lsc_start, lsc_end, genome_length)
    ssc_len = circular_length(ssc_start, ssc_end, genome_length)
    ira_len = circular_length(ira_start, ira_end, genome_length)
    irb_len = circular_length(irb_start, irb_end, genome_length)
    
    # Calculate LSC midpoint (this will be positioned at top)
    lsc_midpoint = _calculate_midpoint(lsc_start, lsc_end, genome_length)
    
    # Rotation offset: how much to rotate so LSC midpoint is at position 0 (top)
    # We want lsc_midpoint to become 0, so we rotate by -lsc_midpoint
    rotation_offset_bp = -lsc_midpoint % genome_length
    rotation_offset_degrees = (rotation_offset_bp / genome_length) * 360.0
    
    result.rotation_offset_bp = rotation_offset_bp
    result.rotation_offset_degrees = rotation_offset_degrees
    
    # Apply rotation to get standardized coordinates
    result.lsc_start_std = (lsc_start + rotation_offset_bp) % genome_length
    result.lsc_end_std = (lsc_end + rotation_offset_bp) % genome_length
    result.ssc_start_std = (ssc_start + rotation_offset_bp) % genome_length
    result.ssc_end_std = (ssc_end + rotation_offset_bp) % genome_length
    result.ira_start_std = (ira_start + rotation_offset_bp) % genome_length
    result.ira_end_std = (ira_end + rotation_offset_bp) % genome_length
    result.irb_start_std = (irb_start + rotation_offset_bp) % genome_length
    result.irb_end_std = (irb_end + rotation_offset_bp) % genome_length
    
    # Determine region order and check if IR swap is needed
    region_order, ir_swapped = _determine_region_order(
        result.lsc_start_std, result.lsc_end_std,
        result.ssc_start_std, result.ssc_end_std,
        result.ira_start_std, result.ira_end_std,
        result.irb_start_std, result.irb_end_std,
        genome_length
    )
    
    result.region_order = region_order
    result.ir_swapped = ir_swapped
    
    # If IR swap needed, swap the coordinates
    if ir_swapped:
        result.ira_start_std, result.irb_start_std = result.irb_start_std, result.ira_start_std
        result.ira_end_std, result.irb_end_std = result.irb_end_std, result.ira_end_std
        result.region_order = "LSC,IRb,SSC,IRa"
    
    return result


def _calculate_midpoint(start: int, end: int, genome_length: int) -> int:
    """Calculate midpoint of a region on circular genome."""
    length = circular_length(start, end, genome_length)
    if start <= end:
        return start + length // 2
    else:
        # Wrap-around case
        return (start + length // 2) % genome_length


def _determine_region_order(
    lsc_start: int, lsc_end: int,
    ssc_start: int, ssc_end: int,
    ira_start: int, ira_end: int,
    irb_start: int, irb_end: int,
    genome_length: int
) -> Tuple[str, bool]:
    """
    Determine the order of regions and apply deterministic IR naming.
    
    IR Naming Convention (deterministic):
    - Traversing clockwise from SSC end:
      - The IR copy immediately after SSC (clockwise) is IRA
      - The IR copy immediately before SSC (clockwise) is IRB
    - This ensures: LSC -> IRB -> SSC -> IRA (canonical clockwise order)
    
    Returns:
        Tuple of (region_order_string, ir_swap_needed)
    """
    # Determine which IR follows SSC (clockwise) - that becomes IRA
    # The other IR (before SSC) becomes IRB
    
    # Calculate distances from SSC end to each IR start (clockwise)
    def clockwise_distance(from_pos: int, to_pos: int) -> int:
        """Calculate clockwise distance on circular genome."""
        dist = to_pos - from_pos
        if dist < 0:
            dist += genome_length
        return dist
    
    ssc_end_pos = ssc_end
    dist_to_ira = clockwise_distance(ssc_end_pos, ira_start)
    dist_to_irb = clockwise_distance(ssc_end_pos, irb_start)
    
    # The IR with shorter clockwise distance from SSC end is IRA (follows SSC)
    # The other IR is IRB (precedes SSC)
    ir_swap_needed = dist_to_irb < dist_to_ira
    
    # Build region order based on start positions
    regions = [
        (lsc_start, "LSC"),
        (ssc_start, "SSC"),
        (ira_start, "IRa"),
        (irb_start, "IRb"),
    ]
    
    regions.sort(key=lambda x: x[0])
    lsc_idx = next(i for i, (_, name) in enumerate(regions) if name == "LSC")
    ordered = regions[lsc_idx:] + regions[:lsc_idx]
    
    region_order = ",".join(name for _, name in ordered)
    
    return region_order, ir_swap_needed


def apply_rotation_to_position(position: int, rotation_offset_bp: int, genome_length: int) -> int:
    """Apply rotation offset to a single position."""
    return (position + rotation_offset_bp) % genome_length


def bp_to_angle_standardized(
    position: int, 
    genome_length: int, 
    rotation_offset_bp: int = 0
) -> float:
    """
    Convert base pair position to angle in degrees.
    
    0 degrees = top (12 o'clock)
    Angles increase clockwise.
    
    Args:
        position: Base pair position (0-indexed)
        genome_length: Total genome length
        rotation_offset_bp: Rotation offset to apply
    
    Returns:
        Angle in degrees (0-360)
    """
    rotated_pos = (position + rotation_offset_bp) % genome_length
    return (rotated_pos / genome_length) * 360.0


def get_boundary_tick_positions(
    std_result: StandardizationResult,
    genome_length: int
) -> List[Tuple[int, str]]:
    """
    Get positions for boundary tick marks.
    
    Returns list of (position_bp, junction_name) tuples.
    Junction names: JLB (LSC/IRb), JSB (IRb/SSC), JSA (SSC/IRa), JLA (IRa/LSC)
    """
    if not std_result.origin_standardized:
        return []
    
    ticks = []
    
    # After standardization, the order is LSC -> IRb -> SSC -> IRa
    # JLB: LSC end / IRb start
    if std_result.lsc_end_std is not None:
        ticks.append((std_result.lsc_end_std, "JLB"))
    
    # JSB: IRb end / SSC start
    if std_result.irb_end_std is not None:
        ticks.append((std_result.irb_end_std, "JSB"))
    
    # JSA: SSC end / IRa start  
    if std_result.ssc_end_std is not None:
        ticks.append((std_result.ssc_end_std, "JSA"))
    
    # JLA: IRa end / LSC start
    if std_result.ira_end_std is not None:
        ticks.append((std_result.ira_end_std, "JLA"))
    
    return ticks


# Label priority scoring for compact mode
LABEL_PRIORITY = {
    "rrna": 100,      # Ribosomal RNA highest priority
    "rrn16": 100,
    "rrn23": 100,
    "rrn5": 90,
    "rrn4.5": 90,
    "rbcL": 85,       # Important markers
    "matK": 85,
    "psbA": 80,
    "atpB": 75,
    "ndhF": 75,
    "ycf1": 70,
    "ycf2": 70,
    "accD": 65,
    "clpP": 65,
    "rpoB": 60,
    "rpoC1": 60,
    "rpoC2": 60,
    # CDS/genes get base priority by length
    "cds_base": 50,
    # tRNA lowest priority
    "trna": 30,
}


def get_label_priority(feature_name: str, feature_type: str, feature_length: int) -> int:
    """
    Calculate label priority for compact mode.
    
    Higher values = higher priority = more likely to be shown.
    
    Args:
        feature_name: Name of the feature
        feature_type: Type (CDS, tRNA, rRNA, gene)
        feature_length: Length in bp
    
    Returns:
        Priority score (0-100)
    """
    name_lower = feature_name.lower()
    
    # Check specific gene names first
    for key, priority in LABEL_PRIORITY.items():
        if key.lower() in name_lower:
            return priority
    
    # Check by type
    if feature_type.lower() == "rrna":
        return 95
    elif feature_type.lower() == "trna":
        return LABEL_PRIORITY["trna"]
    
    # For CDS/genes, use length-based priority
    # Longer genes get higher priority
    base = LABEL_PRIORITY["cds_base"]
    length_bonus = min(20, feature_length // 500)  # Up to +20 for long genes
    
    return base + length_bonus


def filter_labels_compact(
    labels: List[dict],
    max_labels: int = 40,
    min_angular_separation: float = 5.0
) -> List[dict]:
    """
    Filter labels for compact mode to reduce clutter.
    
    Algorithm:
    1. Sort by priority (descending)
    2. Greedily select labels maintaining minimum angular separation
    3. Stop when max_labels reached
    
    Args:
        labels: List of label dicts with 'angle' and 'priority' keys
        max_labels: Maximum number of labels to show
        min_angular_separation: Minimum degrees between labels
    
    Returns:
        Filtered list of labels
    """
    if len(labels) <= max_labels:
        return labels
    
    # Sort by priority (highest first)
    sorted_labels = sorted(labels, key=lambda x: x.get('priority', 0), reverse=True)
    
    selected = []
    selected_angles = []
    
    for label in sorted_labels:
        if len(selected) >= max_labels:
            break
        
        angle = label.get('angle', 0) % 360
        
        # Check angular separation from already selected labels
        too_close = False
        for sel_angle in selected_angles:
            diff = min(abs(angle - sel_angle), 360 - abs(angle - sel_angle))
            if diff < min_angular_separation:
                too_close = True
                break
        
        if not too_close:
            selected.append(label)
            selected_angles.append(angle)
    
    return selected
