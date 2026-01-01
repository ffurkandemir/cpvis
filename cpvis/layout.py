"""
Layout engine for circular genome visualization.
Provides deterministic coordinate mapping and collision resolution.

Supports origin standardization for standard plastome maps:
- LSC at top (12 o'clock position)
- SSC at bottom (6 o'clock position)  
- IRB on left side, IRA on right side
"""

import math
from dataclasses import dataclass, field
from enum import Enum
from typing import Optional, Dict, List

from .model import Feature, FeatureType, Genome, Region, RegionType, Strand
from .standardize import (
    LabelMode, GCTrackStyle, CenterLabelMode,
    StandardizationResult, calculate_rotation_offset,
    bp_to_angle_standardized, get_boundary_tick_positions,
    get_label_priority, filter_labels_compact
)
from .style import CPVIS_PALETTE, get_color_for_category, get_legend_order


# =============================================================================
# STYLE CONSTANTS - Consistent styling for labels and leader lines
# =============================================================================

# Label styling
LABEL_FONT_FAMILY = "Arial, sans-serif"
LABEL_COLOR = "#000000"
LABEL_COLOR_SECONDARY = "#333333"

# Leader line styling  
LEADER_LINE_COLOR = "#333333"
LEADER_LINE_WIDTH = 0.5

# Font sizes (dynamic based on label count)
LABEL_FONT_SIZE_SPARSE = 9.0    # < 50 labels
LABEL_FONT_SIZE_NORMAL = 7.0   # 50-100 labels
LABEL_FONT_SIZE_DENSE = 5.5    # > 100 labels

# Collision avoidance parameters
MIN_ANGULAR_SEPARATION = 3.0   # Minimum degrees between labels
MAX_LABEL_DISPLACEMENT = 25.0  # Maximum angular displacement from feature
STACKING_OFFSET_PX = 12        # Pixels between stacking levels


class TrackType(Enum):
    """Types of visualization tracks."""
    REGION = "region"      # LSC/SSC/IR bands (Outermost)
    GENE_OUTER = "outer"   # Genes on + strand
    GENE_INNER = "inner"   # Genes on - strand
    GC = "gc"              # GC content
    LABEL = "label"        # Gene labels


@dataclass
class TrackConfig:
    """Configuration for a visualization track."""
    track_type: TrackType
    inner_radius: float   # Inner radius as fraction (0-1)
    outer_radius: float   # Outer radius as fraction (0-1)
    visible: bool = True


@dataclass
class ArcElement:
    """A circular arc element for drawing."""
    start_angle: float    # Degrees, 0 = top, clockwise
    end_angle: float
    inner_radius: float   # Absolute radius in pixels
    outer_radius: float
    color: str
    stroke_color: Optional[str] = None
    stroke_width: float = 0.5
    label: Optional[str] = None
    feature_type: Optional[FeatureType] = None
    is_arrow: bool = False
    strand: Optional[Strand] = None
    category: str = "other"  # For legend grouping


@dataclass
class LabelElement:
    """A text label element."""
    text: str
    angle: float          # Position angle in degrees
    radius: float         # Radius for label placement
    anchor: str = "start" # Text anchor: start, middle, end
    font_size: float = 8
    rotation: float = 0   # Text rotation
    color: str = "#333333"


@dataclass  
class LineElement:
    """A line element (for leader lines)."""
    x1: float
    y1: float
    x2: float
    y2: float
    color: str = "#666666"
    stroke_width: float = 0.5


@dataclass
class TickElement:
    """A tick mark element for scale."""
    angle: float              # Position angle in degrees
    inner_radius: float       # Inner radius of tick
    outer_radius: float       # Outer radius of tick
    is_major: bool = False    # True for major ticks
    label: Optional[str] = None  # Label text (for major ticks)
    color: str = "#333333"
    stroke_width: float = 1.0


@dataclass
class RegionInfo:
    """Information about quadripartite regions for rendering."""
    name: str                    # LSC, SSC, IRa, IRb
    start_angle: float           # Start angle in degrees
    end_angle: float             # End angle in degrees
    color: str                   # Region color
    is_inferred: bool = False    # True if detected (not annotated)
    confidence: str = "high"     # high, medium, low, na


@dataclass
class LayoutResult:
    """Result of layout calculation."""
    width: int
    height: int
    center_x: float
    center_y: float
    arcs: list[ArcElement] = field(default_factory=list)
    labels: list[LabelElement] = field(default_factory=list)
    lines: list[LineElement] = field(default_factory=list)
    gc_path: Optional[str] = None  # SVG path for GC content
    # Quadripartite region info for specialized rendering
    regions_info: list[RegionInfo] = field(default_factory=list)
    regions_available: bool = False  # True if regions were detected/annotated
    regions_confidence: str = "na"   # Overall confidence level
    # Backbone and tick marks
    backbone_radius: float = 0.0     # Radius for backbone circle
    ticks: list[TickElement] = field(default_factory=list)  # Scale tick marks
    genome_length: int = 0           # Genome length for tick calculation


# Standard Track Configuration
# Optimized for clear visual separation between strands
DEFAULT_TRACKS = [
    # Outermost: Region bands (structural ring)
    TrackConfig(TrackType.REGION, 0.96, 1.00),
    
    # Outer ring: Forward strand (+)
    # Wider track (8% width) for better feature visibility
    TrackConfig(TrackType.GENE_OUTER, 0.86, 0.94),
    
    # Visual gap: 5% of radius (0.86 - 0.81)
    # Provides clear separation between strands
    
    # Inner ring: Reverse strand (-)
    # Slightly narrower (6% width) but still prominent
    TrackConfig(TrackType.GENE_INNER, 0.75, 0.81),
    
    # Label placement track
    TrackConfig(TrackType.LABEL, 1.08, 1.08),
    
    # GC Content track (innermost)
    # Adjusted for new track spacing
    TrackConfig(TrackType.GC, 0.50, 0.70), 
]

# Region colors from cpvis style palette
REGION_COLORS = {
    RegionType.LSC: CPVIS_PALETTE["LSC"],
    RegionType.SSC: CPVIS_PALETTE["SSC"],
    RegionType.IRA: CPVIS_PALETTE["IRa"],
    RegionType.IRB: CPVIS_PALETTE["IRb"],
}

# Functional categories for gene coloring and legend (legacy support)
FUNCTIONAL_CATEGORIES: Dict[str, Dict] = {
    "photosystem_i": {
        "label": "Photosystem I",
        "color": CPVIS_PALETTE["photosystem_i"],
        "terms": ["psa"]
    },
    "photosystem_ii": {
        "label": "Photosystem II", 
        "color": CPVIS_PALETTE["photosystem_ii"],
        "terms": ["psb"]
    },
    "cytochrome": {
        "label": "Cytochrome b/f complex",
        "color": CPVIS_PALETTE["cytochrome"],
        "terms": ["pet"]
    },
    "atp_synthase": {
        "label": "ATP synthase",
        "color": CPVIS_PALETTE["atp_synthase"],
        "terms": ["atp"]
    },
    "ndh": {
        "label": "NADH dehydrogenase",
        "color": CPVIS_PALETTE["nadh_dehydrogenase"],
        "terms": ["ndh"]
    },
    "rubisco": {
        "label": "RubisCO large subunit",
        "color": CPVIS_PALETTE["rubisco"],
        "terms": ["rbcl"]
    },
    "rna_polymerase": {
        "label": "RNA polymerase",
        "color": CPVIS_PALETTE["rna_polymerase"],
        "terms": ["rpo"]
    },
    "ribosomal_small": {
        "label": "Ribosomal proteins (SSU)",
        "color": CPVIS_PALETTE["ribosomal_ssu"],
        "terms": ["rps"]
    },
    "ribosomal_large": {
        "label": "Ribosomal proteins (LSU)",
        "color": CPVIS_PALETTE["ribosomal_lsu"],
        "terms": ["rpl"]
    },
    "trna": {
        "label": "Transfer RNAs",
        "color": CPVIS_PALETTE["transfer_rna"],
        "terms": []
    },
    "rrna": {
        "label": "Ribosomal RNAs",
        "color": CPVIS_PALETTE["ribosomal_rna"],
        "terms": []
    },
    "clpp_matk": {
        "label": "clpP, matK",
        "color": CPVIS_PALETTE["clpp"],
        "terms": ["clpp", "matk"]
    },
    "other": {
        "label": "Other genes",
        "color": CPVIS_PALETTE["other_proteins"],
        "terms": ["acc", "cem", "inf"]
    },
    "ycf": {
        "label": "Hypothetical proteins (ycf)",
        "color": CPVIS_PALETTE["hypothetical"],
        "terms": ["ycf"]
    }
}

DEFAULT_WHITELIST = {
    "rbcL", "matK", "psbA", "psbB", "psbC", "psbD", "psaA", "psaB",
    "atpA", "atpB", "atpF", "ndhA", "ndhB", "ndhF", "rpoA", "rpoB", "rpoC1",
    "rps2", "rps4", "rrn16", "rrn23", "ycf1", "ycf2", "accD", "clpP"
}


def bp_to_angle(position: int, genome_length: int) -> float:
    return (position / genome_length) * 360.0


def angle_to_xy(angle: float, radius: float, cx: float, cy: float) -> tuple[float, float]:
    rad = math.radians(angle - 90)
    x = cx + radius * math.cos(rad)
    y = cy + radius * math.sin(rad)
    return (x, y)


def get_feature_style(feature: Feature) -> tuple[str, str]:
    """Return (color, category_key) for a feature."""
    name = feature.name.lower()
    
    # Check types first
    if feature.feature_type == FeatureType.TRNA:
        return FUNCTIONAL_CATEGORIES["trna"]["color"], "trna"
    if feature.feature_type == FeatureType.RRNA:
        return FUNCTIONAL_CATEGORIES["rrna"]["color"], "rrna"
        
    # Check name matches in defined order
    for cat_key, info in FUNCTIONAL_CATEGORIES.items():
        if cat_key in ("trna", "rrna", "other"): continue
        for term in info["terms"]:
            if term in name:
                return info["color"], cat_key
                
    return FUNCTIONAL_CATEGORIES["other"]["color"], "other"


class CircularLayout:
    """
    Layout engine for circular genome visualization.
    
    Supports origin standardization to produce standard plastome maps
    with LSC at top, SSC at bottom, and IRs on sides.
    """
    
    def __init__(
        self, 
        canvas_size: int = 800, 
        padding: int = 80, 
        tracks: Optional[list[TrackConfig]] = None, 
        whitelist: Optional[set[str]] = None,
        standardize_origin: bool = True,
        label_mode: LabelMode = LabelMode.COMPACT,
        gc_track_style: GCTrackStyle = GCTrackStyle.FILL,
        show_boundary_ticks: bool = True,
        gc_window: int = 500,
        gc_step: int = 500,
        # Label control parameters (Part 2)
        label_min_bp: int = 50,
        label_max_count: Optional[int] = None,
        label_font_size: Optional[float] = None,
        leader_line_width: float = 0.5,
        # Display control parameters (Part 4)
        gc_opacity: float = 0.3,
        gc_baseline: str = "mean",
        minor_tick_interval: int = 10000,   # 10 kb
        major_tick_interval: int = 50000,   # 50 kb
        show_tick_labels: bool = True,
    ):
        self.canvas_size = canvas_size
        self.padding = padding
        self.tracks = tracks or DEFAULT_TRACKS
        self.whitelist = whitelist or DEFAULT_WHITELIST
        self.center = canvas_size / 2
        self.max_radius = (canvas_size - 2 * padding) / 2
        
        # Standardization options
        self.standardize_origin = standardize_origin
        self.label_mode = label_mode
        self.gc_track_style = gc_track_style
        self.show_boundary_ticks = show_boundary_ticks
        
        # GC content options
        self.gc_window = gc_window
        self.gc_step = gc_step
        self.gc_opacity = gc_opacity
        self.gc_baseline = gc_baseline
        
        # Label control options
        self.label_min_bp = label_min_bp
        self.label_max_count = label_max_count
        self.label_font_size = label_font_size
        self.leader_line_width = leader_line_width
        
        # Tick mark options
        self.minor_tick_interval = minor_tick_interval
        self.major_tick_interval = major_tick_interval
        self.show_tick_labels = show_tick_labels
        
        # Standardization result (populated during layout)
        self.std_result: Optional[StandardizationResult] = None
        self.rotation_offset_bp: int = 0
    
    def layout(
        self, 
        genome: Genome, 
        show_gc: bool = True,
        boundary_report: Optional['BoundaryReport'] = None
    ) -> LayoutResult:
        """
        Perform layout calculation for genome visualization.
        
        Args:
            genome: Genome object with features and regions
            show_gc: Whether to include GC content track
            boundary_report: Optional boundary report with region coordinates
        
        Returns:
            LayoutResult with all positioned elements
        """
        result = LayoutResult(self.canvas_size, self.canvas_size, self.center, self.center)
        
        # Calculate standardization if requested and regions available
        self._calculate_standardization(genome, boundary_report)
        
        # Regions (with standardized coordinates)
        result.arcs.extend(self._layout_regions(genome))
        
        # Boundary ticks
        if self.show_boundary_ticks and self.std_result and self.std_result.origin_standardized:
            result.arcs.extend(self._layout_boundary_ticks(genome.length))
        
        # Features (Split tracks)
        result.arcs.extend(self._layout_features(genome))
        
        # Labels
        labels, lines = self._layout_labels(genome)
        result.labels.extend(labels)
        result.lines.extend(lines)
        
        # GC
        if show_gc and genome.sequence:
            result.gc_path = self._layout_gc_content(genome)
        
        # Populate quadripartite region info
        result.regions_info, result.regions_available, result.regions_confidence = \
            self._build_region_info(genome, boundary_report)
        
        # Backbone and tick marks
        result.backbone_radius = self._get_backbone_radius()
        result.ticks = self._layout_ticks(genome.length)
        result.genome_length = genome.length
            
        return result
    
    def _build_region_info(
        self, 
        genome: Genome, 
        boundary_report: Optional['BoundaryReport'] = None
    ) -> tuple[list['RegionInfo'], bool, str]:
        """Build region info for quadripartite band rendering.
        
        Returns:
            Tuple of (region_info_list, regions_available, confidence)
        """
        from .plastome import RegionStatus, DetectionConfidence
        
        regions_info = []
        
        # Determine if regions are available and confidence
        if boundary_report:
            status = boundary_report.status
            confidence = boundary_report.confidence.value if boundary_report.confidence else "na"
            is_inferred = status == RegionStatus.DETECTED
            
            # Check if we have valid region data
            has_regions = (
                boundary_report.lsc_start is not None and
                boundary_report.ira_start is not None
            )
            
            if not has_regions:
                return [], False, confidence
            
            # Build region info from boundary report
            region_data = [
                ("LSC", boundary_report.lsc_start, boundary_report.lsc_end, REGION_COLORS[RegionType.LSC]),
                ("SSC", boundary_report.ssc_start, boundary_report.ssc_end, REGION_COLORS[RegionType.SSC]),
                ("IRa", boundary_report.ira_start, boundary_report.ira_end, REGION_COLORS[RegionType.IRA]),
                ("IRb", boundary_report.irb_start, boundary_report.irb_end, REGION_COLORS[RegionType.IRB]),
            ]
            
            for name, start, end, color in region_data:
                if start is not None and end is not None:
                    start_angle = self._bp_to_angle(start, genome.length)
                    end_angle = self._bp_to_angle(end, genome.length)
                    regions_info.append(RegionInfo(
                        name=name,
                        start_angle=start_angle,
                        end_angle=end_angle,
                        color=color,
                        is_inferred=is_inferred,
                        confidence=confidence
                    ))
            
            return regions_info, True, confidence
        
        # Fallback to genome.regions
        if genome.regions:
            for region in genome.regions:
                start_angle = self._bp_to_angle(region.start, genome.length)
                end_angle = self._bp_to_angle(region.end, genome.length)
                regions_info.append(RegionInfo(
                    name=region.region_type.value,
                    start_angle=start_angle,
                    end_angle=end_angle,
                    color=REGION_COLORS.get(region.region_type, "#EEEEEE"),
                    is_inferred=False,
                    confidence="high"
                ))
            return regions_info, True, "high"
        
        return [], False, "na"
    
    def _calculate_standardization(self, genome: Genome, boundary_report: Optional['BoundaryReport'] = None):
        """Calculate rotation offset for origin standardization."""
        if not self.standardize_origin:
            self.std_result = None
            self.rotation_offset_bp = 0
            return
        
        # Get region coordinates from boundary report or genome regions
        lsc_start = lsc_end = ssc_start = ssc_end = None
        ira_start = ira_end = irb_start = irb_end = None
        
        if boundary_report:
            lsc_start = boundary_report.lsc_start
            lsc_end = boundary_report.lsc_end
            ssc_start = boundary_report.ssc_start
            ssc_end = boundary_report.ssc_end
            ira_start = boundary_report.ira_start
            ira_end = boundary_report.ira_end
            irb_start = boundary_report.irb_start
            irb_end = boundary_report.irb_end
        else:
            # Try to get from genome regions
            for region in genome.regions:
                if region.region_type == RegionType.LSC:
                    lsc_start, lsc_end = region.start, region.end
                elif region.region_type == RegionType.SSC:
                    ssc_start, ssc_end = region.start, region.end
                elif region.region_type == RegionType.IRA:
                    ira_start, ira_end = region.start, region.end
                elif region.region_type == RegionType.IRB:
                    irb_start, irb_end = region.start, region.end
        
        self.std_result = calculate_rotation_offset(
            genome.length,
            lsc_start, lsc_end,
            ssc_start, ssc_end,
            ira_start, ira_end,
            irb_start, irb_end,
        )
        
        self.rotation_offset_bp = self.std_result.rotation_offset_bp if self.std_result else 0
    
    def _bp_to_angle(self, position: int, genome_length: int) -> float:
        """Convert bp position to angle, applying rotation offset."""
        return bp_to_angle_standardized(position, genome_length, self.rotation_offset_bp)

    def _layout_boundary_ticks(self, genome_length: int) -> list[ArcElement]:
        """Create tick marks at region boundaries.
        
        Draws short, thick marks at LSC/IRb, IRb/SSC, SSC/IRa, IRa/LSC junctions
        on the inner edge of the region ring, similar to reference style.
        """
        arcs = []
        if not self.std_result:
            return arcs
        
        tick_positions = get_boundary_tick_positions(self.std_result, genome_length)
        
        # Tick mark dimensions - thicker and more visible
        tick_width_degrees = 1.0  # Wider tick for visibility
        track = self._get_track(TrackType.REGION)
        if not track:
            return arcs
        
        # Extend inward from region ring for clear boundary marking
        inner = track.inner_radius * self.max_radius - 12  # More prominent inward extension
        outer = track.outer_radius * self.max_radius + 6   # Slight outward extension
        
        for position, junction_name in tick_positions:
            angle = self._bp_to_angle(position, genome_length)
            
            arcs.append(ArcElement(
                start_angle=angle - tick_width_degrees / 2,
                end_angle=angle + tick_width_degrees / 2,
                inner_radius=inner,
                outer_radius=outer,
                color="#1A1A1A",  # Darker color for tick marks
                stroke_color=None,
                stroke_width=0,
                label=junction_name,
                category="boundary_tick"
            ))
        
        return arcs

    def _layout_regions(self, genome: Genome) -> list[ArcElement]:
        arcs = []
        track = self._get_track(TrackType.REGION)
        if not track: return arcs
        
        inner = track.inner_radius * self.max_radius
        outer = track.outer_radius * self.max_radius
        
        for region in genome.regions:
            arcs.append(ArcElement(
                self._bp_to_angle(region.start, genome.length),
                self._bp_to_angle(region.end, genome.length),
                inner, outer,
                REGION_COLORS.get(region.region_type, "#EEEEEE"),
                stroke_color="#333333", stroke_width=0.8,  # Reduced for subtlety
                label=region.region_type.value,
                category="region"
            ))
        return arcs

    
    def _detect_overlaps(self, features: list, genome_length: int) -> dict:
        """Detect overlapping features and assign to stacking lanes.
        
        Uses greedy algorithm to minimize number of lanes needed.
        Features on same strand that overlap are placed in different lanes.
        
        Args:
            features: List of Feature objects
            genome_length: Total genome length for wraparound handling
        
        Returns:
            Dict mapping feature index to lane number (0, 1, 2, ...)
        """
        lane_assignments = {}
        
        # Group features by strand
        forward_features = [(i, f) for i, f in enumerate(features) 
                           if f.strand == Strand.FORWARD]
        reverse_features = [(i, f) for i, f in enumerate(features) 
                           if f.strand == Strand.REVERSE]
        
        # Process each strand separately
        for group in [forward_features, reverse_features]:
            if not group:
                continue
            
            # Sort by start position
            sorted_group = sorted(group, key=lambda x: x[1].start)
            
            # Track end position of each lane
            lanes = []  # List of (end_position, last_feature_index)
            
            for feat_idx, feature in sorted_group:
                # Find first available lane (where this feature doesn't overlap)
                assigned_lane = None
                
                for lane_num, lane_end in enumerate(lanes):
                    # Check if lane is free (current feature starts after previous ends)
                    if feature.start >= lane_end:
                        assigned_lane = lane_num
                        lanes[lane_num] = feature.end
                        break
                
                # If no free lane found, create new lane
                if assigned_lane is None:
                    assigned_lane = len(lanes)
                    lanes.append(feature.end)
                
                lane_assignments[feat_idx] = assigned_lane
        
        return lane_assignments

    def _layout_features(self, genome: Genome) -> list[ArcElement]:
        """Layout features with overlap detection and lane stacking.
        
        Features on the same strand that overlap are placed in different lanes
        within their track to prevent visual merging.
        """
        arcs = []
        track_outer = self._get_track(TrackType.GENE_OUTER)
        track_inner = self._get_track(TrackType.GENE_INNER)
        
        if not track_outer or not track_inner:
            return arcs
        
        # Detect overlaps and assign features to lanes
        lane_assignments = self._detect_overlaps(genome.features, genome.length)
        
        # Calculate maximum lanes needed for each strand
        forward_lanes = max([lane_assignments.get(i, 0) for i, f in enumerate(genome.features) 
                            if f.strand == Strand.FORWARD] or [0]) + 1
        reverse_lanes = max([lane_assignments.get(i, 0) for i, f in enumerate(genome.features) 
                            if f.strand == Strand.REVERSE] or [0]) + 1
        
        for i, feature in enumerate(genome.features):
            color, category = get_feature_style(feature)
            
            # Get lane assignment for this feature
            lane = lane_assignments.get(i, 0)
            
            # Determine track and lane configuration
            if feature.strand == Strand.FORWARD:
                track = track_outer
                max_lanes = forward_lanes
            else:
                track = track_inner
                max_lanes = reverse_lanes
            
            # Calculate lane-based radii
            # Divide track height into equal lanes
            track_height = track.outer_radius - track.inner_radius
            lane_height = track_height / max_lanes if max_lanes > 1 else track_height
            
            # Apply lane offset
            inner = (track.inner_radius + lane * lane_height) * self.max_radius
            outer = (track.inner_radius + (lane + 1) * lane_height) * self.max_radius
            
            # Determine shape (Arrow for CDS/Gene, Block for others)
            is_arrow = (feature.feature_type in (FeatureType.CDS, FeatureType.GENE))
            
            arcs.append(ArcElement(
                self._bp_to_angle(feature.start, genome.length),
                self._bp_to_angle(feature.end, genome.length),
                inner, outer,
                color,
                stroke_color="black",
                stroke_width=0.5,
                label=feature.name,
                feature_type=feature.feature_type,
                is_arrow=is_arrow,
                strand=feature.strand,
                category=category
            ))
        
        return arcs

    def _layout_labels(self, genome: Genome, dedupe: bool=True, min_feature_bp: int=50) -> tuple:
        labels, lines = [], []
        track = self._get_track(TrackType.LABEL)
        if not track: return labels, lines
        
        label_radius = track.inner_radius * self.max_radius
        feature_radius = 0.90 * self.max_radius 
        
        # Filter candidates
        candidates = []
        for feature in genome.features:
            if feature.name in self.whitelist:
                candidates.append(feature)
            elif feature.feature_type == FeatureType.TRNA:
                 candidates.append(feature)
        
        # Count duplicates before dedupe
        from collections import Counter
        name_counts = Counter(f.name for f in candidates)
        
        # Dedupe logic
        candidates = [f for f in candidates if f.length >= self.label_min_bp or f.feature_type==FeatureType.TRNA]
        if dedupe:
             seen = set()
             final_cands = []
             for f in sorted(candidates, key=lambda x: x.length, reverse=True):
                 if f.name not in seen:
                     final_cands.append(f)
                     seen.add(f.name)
             candidates = final_cands
        
        # Apply max count limit if specified
        if self.label_max_count and len(candidates) > self.label_max_count:
            # Keep highest priority labels
            candidates = sorted(candidates, key=lambda f: (
                get_label_priority(f.name, f.feature_type.value, f.length),
                f.length
            ), reverse=True)[:self.label_max_count]
        
        candidates.sort(key=lambda f: f.midpoint)
        
        # Dynamic font size based on label density (or override)
        if self.label_font_size:
            font_size = self.label_font_size
        else:
            count = len(candidates)
        if count < 50:
            font_size = LABEL_FONT_SIZE_SPARSE
        elif count < 100:
            font_size = LABEL_FONT_SIZE_NORMAL
        else:
            font_size = LABEL_FONT_SIZE_DENSE
        
        label_data = []
        for feat in candidates:
            # Apply rotation offset to angle
            angle = self._bp_to_angle(feat.midpoint, genome.length) % 360
            priority = get_label_priority(feat.name, feat.feature_type.value, feat.length)
            
            # Keep label names clean - preserve gene names exactly as in annotation
            # Copy count information stored separately for potential future use
            display_name = feat.name
            
            label_data.append({
                'feature': feat, 'angle': angle, 'original_angle': angle,
                'name': display_name,
                'priority': priority,
                'char_count': len(display_name),
                'copy_count': name_counts[feat.name]  # Track duplicates without displaying
            })
        
        # Apply compact mode filtering if enabled
        if self.label_mode == LabelMode.COMPACT:
            label_data = filter_labels_compact(
                label_data, max_labels=40, min_angular_separation=MIN_ANGULAR_SEPARATION
            )
            
        # Resolve collisions with improved algorithm
        label_data = self._resolve_label_collisions(
            label_data, 
            label_radius, 
            font_size=font_size,
            min_angular_separation=MIN_ANGULAR_SEPARATION,
            max_displacement=MAX_LABEL_DISPLACEMENT
        )
        
        for pos in label_data:
            if pos.get('hidden'):
                continue
            
            angle = pos['angle']
            anchor = "start" if 0 <= angle <= 180 else "end"
            rot = angle - 90 if 0 <= angle <= 180 else angle + 90
            
            # Apply stacking offset for dense regions
            effective_radius = label_radius + pos.get('radius_offset', 0)
            
            # Use consistent styling constants
            labels.append(LabelElement(
                pos['name'], angle, effective_radius, anchor, font_size, rot, LABEL_COLOR
            ))
            
            # Leader line from feature to label (consistent styling)
            fx, fy = angle_to_xy(pos['original_angle'], feature_radius, self.center, self.center)
            lx, ly = angle_to_xy(angle, effective_radius - 2, self.center, self.center)
            lines.append(LineElement(fx, fy, lx, ly, LEADER_LINE_COLOR, LEADER_LINE_WIDTH))
            
        return labels, lines

    def _resolve_label_collisions(
        self, 
        data: list, 
        radius: float, 
        font_size: float = 7.0,
        min_angular_separation: float = 3.0,
        max_displacement: float = 25.0,
        iterations: int = 10,
        **kwargs
    ) -> list:
        """
        Resolve label collisions with improved algorithm.
        
        Features:
        - Minimum angular separation enforcement with circular distance
        - Label stacking in dense regions (radial offset)
        - Leader line crossing minimization
        - Maximum displacement limit to keep labels near features
        - Early convergence detection
        
        Args:
            data: List of label dicts with 'angle', 'original_angle', 'char_count'
            radius: Base label radius
            font_size: Font size for width calculation
            min_angular_separation: Minimum degrees between labels
            max_displacement: Maximum angular displacement from original position
            iterations: Number of relaxation iterations
        """
        if len(data) < 2:
            return data
        
        # Calculate angular width for each label (improved font metrics)
        for item in data:
            # Use slightly better character width estimate
            w_px = item['char_count'] * font_size * 0.65
            item['angle_width'] = (w_px / (2 * math.pi * radius)) * 360
            item['stacking_level'] = 0  # For radial stacking in dense regions
        
        # Sort by angle for sequential processing
        data.sort(key=lambda x: x['angle'])
        
        # Phase 1: Iterative collision resolution with improved convergence
        convergence_threshold = 0.01  # degrees
        for iteration in range(iterations):
            moved = False
            max_adjustment = 0.0
            
            for i in range(len(data)):
                current = data[i]
                next_item = data[(i + 1) % len(data)]
                
                # Calculate required separation (account for label widths)
                min_sep = max(
                    min_angular_separation,
                    (current['angle_width'] + next_item['angle_width']) / 2 + 1.5
                )
                
                # Calculate angular difference (handle wraparound)
                if i == len(data) - 1:
                    # Last item to first (wraparound)
                    diff = (360 - current['angle']) + next_item['angle']
                else:
                    diff = next_item['angle'] - current['angle']
                
                if diff < min_sep and diff > 0:
                    # Calculate push amount
                    push = (min_sep - diff) / 2
                    
                    # Apply push with displacement limit
                    new_cur_angle = current['angle'] - push
                    new_next_angle = next_item['angle'] + push
                    
                    # Calculate circular distance from original position
                    def circular_distance(a1: float, a2: float) -> float:
                        """Calculate shortest angular distance on circle."""
                        diff = abs(a1 - a2) % 360
                        return min(diff, 360 - diff)
                    
                    cur_disp = circular_distance(new_cur_angle, current['original_angle'])
                    next_disp = circular_distance(new_next_angle, next_item['original_angle'])
                    
                    # Apply adjustments respecting displacement limit
                    if cur_disp <= max_displacement:
                        current['angle'] = new_cur_angle
                        max_adjustment = max(max_adjustment, push)
                        moved = True
                    if next_disp <= max_displacement:
                        next_item['angle'] = new_next_angle
                        max_adjustment = max(max_adjustment, push)
                        moved = True
            
            # Early exit if converged
            if not moved or max_adjustment < convergence_threshold:
                break
        
        # Phase 2: Identify dense regions and apply stacking
        self._apply_label_stacking(data, min_angular_separation, radius)
        
        # Phase 3: Minimize leader line crossings
        self._minimize_leader_crossings(data)
        
        # Normalize angles to [0, 360)
        for item in data:
            item['angle'] = item['angle'] % 360
        
        return data
    
    def _apply_label_stacking(
        self, 
        data: list, 
        min_sep: float,
        base_radius: float
    ) -> None:
        """
        Apply radial stacking for labels in dense regions.
        
        When labels cannot be separated angularly, stack them radially
        at different distances from center. Uses priority-aware placement
        to keep important labels at the base radius.
        """
        # Sort by angle for grouping
        data.sort(key=lambda x: x['angle'])
        
        # Identify clusters of overlapping labels with improved threshold
        clusters = []
        current_cluster = [data[0]] if data else []
        
        # Use slightly stricter clustering threshold for better grouping
        cluster_threshold = min_sep * 1.8
        
        for i in range(1, len(data)):
            prev = data[i - 1]
            curr = data[i]
            diff = curr['angle'] - prev['angle']
            
            # If too close, add to current cluster
            if diff < cluster_threshold:
                current_cluster.append(curr)
            else:
                # Save cluster if it has multiple labels
                if len(current_cluster) > 1:
                    clusters.append(current_cluster)
                current_cluster = [curr]
        
        # Handle last cluster
        if len(current_cluster) > 1:
            clusters.append(current_cluster)
        
        # Apply priority-aware stacking to each cluster
        for cluster in clusters:
            # Sort cluster by priority (high priority stays at base level)
            cluster.sort(key=lambda x: x.get('priority', 0), reverse=True)
            
            # Apply alternating stacking for visual balance
            # High priority at base, others alternate inward/outward
            for level, item in enumerate(cluster):
                item['stacking_level'] = level
                
                if level == 0:
                    # Highest priority stays at base radius
                    item['radius_offset'] = 0
                elif level % 2 == 1:
                    # Odd levels go outward
                    item['radius_offset'] = ((level + 1) // 2) * STACKING_OFFSET_PX
                else:
                    # Even levels go inward (negative offset handled in rendering)
                    # For now, stack outward only to avoid overlapping with features
                    item['radius_offset'] = (level // 2) * STACKING_OFFSET_PX
    
    def _minimize_leader_crossings(self, data: list) -> None:
        """
        Minimize leader line crossings by local swaps.
        
        Uses a greedy heuristic: if swapping two adjacent labels
        reduces the total crossing count, perform the swap.
        Includes early exit when crossing count is acceptably low.
        """
        if len(data) < 3:
            return
        
        # Sort by final angle
        data.sort(key=lambda x: x['angle'])
        
        # Count crossings helper
        def count_crossings(items: list) -> int:
            """Count leader line crossings in current configuration."""
            crossings = 0
            for i in range(len(items)):
                for j in range(i + 1, len(items)):
                    # A crossing occurs when the angular order differs
                    # from the original position order
                    orig_order = items[i]['original_angle'] < items[j]['original_angle']
                    final_order = items[i]['angle'] < items[j]['angle']
                    if orig_order != final_order:
                        crossings += 1
            return crossings
        
        # Try local swaps to reduce crossings
        initial_crossings = count_crossings(data)
        
        # Early exit if crossing count is already very low
        acceptable_threshold = len(data) * 0.1  # 10% crossing rate is acceptable
        if initial_crossings <= acceptable_threshold:
            return
        
        # Iterate with local swaps (limit iterations for performance)
        max_swap_iterations = 5
        for iteration in range(max_swap_iterations):
            improved = False
            for i in range(len(data) - 1):
                # Try swapping angles of adjacent labels
                data[i]['angle'], data[i+1]['angle'] = data[i+1]['angle'], data[i]['angle']
                new_crossings = count_crossings(data)
                
                if new_crossings < initial_crossings:
                    # Keep the swap
                    initial_crossings = new_crossings
                    improved = True
                    
                    # Early exit if we've achieved acceptable crossing count
                    if new_crossings <= acceptable_threshold:
                        return
                else:
                    # Revert swap
                    data[i]['angle'], data[i+1]['angle'] = data[i+1]['angle'], data[i]['angle']
            
            # Stop if no improvement was made in this iteration
            if not improved:
                break

    def _layout_gc_content(self, genome) -> str:
        """Generate GC content path with rotation offset applied.
        
        Uses configurable window and step sizes for sliding window calculation.
        Stores angle information for proper polar path closure.
        """
        if not genome.sequence: return ""
        seq = genome.sequence.upper()
        L = len(seq)
        track = self._get_track(TrackType.GC)
        if not track: return ""
        
        window = self.gc_window
        step = self.gc_step
        base_r = (track.inner_radius + track.outer_radius)/2 * self.max_radius
        amp = (track.outer_radius - track.inner_radius)/2 * self.max_radius
        
        # Calculate all GC values first
        gc_data = []
        for i in range(0, L, step):
            sub = seq[i:i+window]
            gc = (sub.count('G') + sub.count('C')) / len(sub) if sub else 0.5
            gc_data.append((i, gc))
        
        if not gc_data:
            return ""
        
        # Extract GC values for processing
        gc_values = [gc for _, gc in gc_data]
        
        # Optional: smooth with simple moving average (window size 3)
        if len(gc_values) >= 3:
            smoothed = []
            for i in range(len(gc_values)):
                if i == 0 or i == len(gc_values) - 1:
                    smoothed.append(gc_values[i])
                else:
                    smoothed.append((gc_values[i-1] + gc_values[i] + gc_values[i+1]) / 3)
            gc_values = smoothed
        
        # Normalize around mean for better visualization
        gc_mean = sum(gc_values) / len(gc_values) if gc_values else 0.5
        
        # Generate points with angle information
        points = []
        for (pos, _), gc in zip(gc_data, gc_values):
            # Deviation from mean (amplified for visibility)
            dev = (gc - gc_mean) * 4
            r = base_r + dev * amp
            # Apply rotation offset
            a = self._bp_to_angle(pos + window//2, L)
            x, y = angle_to_xy(a, r, self.center, self.center)
            points.append((x, y, a))  # Store angle for proper closure
            
        if not points: return ""
        
        # Generate path based on style
        if self.gc_track_style == GCTrackStyle.FILL:
            return self._gc_filled_path(points, track, L)
        else:
            # Line style - just connect the points
            d = [f"M {points[0][0]:.2f} {points[0][1]:.2f}"]
            for x, y, _ in points[1:]:
                d.append(f"L {x:.2f} {y:.2f}")
            d.append("Z")
            return " ".join(d)
    
    
    def _gc_filled_path(self, points: list, track: TrackConfig, genome_length: int) -> str:
        """Generate filled GC content path with proper polar closure.
        
        Creates a filled area between GC values and a circular baseline.
        Uses actual angles from GC points to avoid wedge artifacts.
        
        Args:
            points: List of (x, y, angle) tuples for GC track points
            track: Track configuration
            genome_length: Total genome length
        
        Returns:
            SVG path string with proper closure
        """
        if not points or len(points) < 2:
            return ""
        
        # Calculate baseline radius (center of track)
        base_r = (track.inner_radius + track.outer_radius) / 2 * self.max_radius
        
        # Extract coordinates and angles from points
        gc_coords = [(x, y) for x, y, _ in points]
        angles = [a for _, _, a in points]
        
        # Start path at first GC point
        d = [f"M {gc_coords[0][0]:.2f} {gc_coords[0][1]:.2f}"]
        
        # Trace along GC values (clockwise around genome)
        for x, y in gc_coords[1:]:
            d.append(f"L {x:.2f} {y:.2f}")
        
        # Generate baseline points using the same angles (in reverse order)
        # This ensures proper alignment and no wedge artifact
        baseline_points = []
        for angle in reversed(angles):
            bx, by = angle_to_xy(angle, base_r, self.center, self.center)
            baseline_points.append((bx, by))
        
        # Connect last GC point to first baseline point
        d.append(f"L {baseline_points[0][0]:.2f} {baseline_points[0][1]:.2f}")
        
        # Trace along baseline (counter-clockwise back to start)
        for bx, by in baseline_points[1:]:
            d.append(f"L {bx:.2f} {by:.2f}")
        
        # Close the path
        d.append("Z")
        return " ".join(d)

    def _get_track(self, type_):
        for t in self.tracks:
            if t.track_type == type_: return t
        return None

    def _get_backbone_radius(self) -> float:
        """Calculate backbone radius (between outer and inner gene tracks)."""
        outer_track = self._get_track(TrackType.GENE_OUTER)
        inner_track = self._get_track(TrackType.GENE_INNER)
        
        if outer_track and inner_track:
            # Backbone sits at the boundary between tracks
            return ((outer_track.inner_radius + inner_track.outer_radius) / 2) * self.max_radius
        
        # Fallback
        return 0.835 * self.max_radius

    def _layout_ticks(self, genome_length: int) -> list['TickElement']:
        """Generate tick marks for genome scale.
        
        Minor ticks at minor_tick_interval, major ticks at major_tick_interval.
        """
        if genome_length <= 0:
            return []
        
        ticks = []
        
        # Calculate tick radii - ticks extend from backbone
        backbone_r = self._get_backbone_radius()
        minor_inner = backbone_r - 3
        minor_outer = backbone_r + 3
        major_inner = backbone_r - 6
        major_outer = backbone_r + 6
        
        # Generate ticks at intervals
        pos = 0
        while pos < genome_length:
            angle = self._bp_to_angle(pos, genome_length)
            is_major = (pos % self.major_tick_interval == 0)
            
            # Skip position 0 (origin) if it would overlap with labels
            if pos == 0:
                pos += self.minor_tick_interval
                continue
            
            if is_major:
                # Major tick with optional label
                label = None
                if self.show_tick_labels:
                    if pos >= 1000000:
                        label = f"{pos // 1000000} Mb"
                    elif pos >= 1000:
                        label = f"{pos // 1000} kb"
                    else:
                        label = str(pos)
                
                ticks.append(TickElement(
                    angle=angle,
                    inner_radius=major_inner,
                    outer_radius=major_outer,
                    is_major=True,
                    label=label,
                    color="#333333",
                    stroke_width=1.5
                ))
            else:
                # Minor tick (no label)
                ticks.append(TickElement(
                    angle=angle,
                    inner_radius=minor_inner,
                    outer_radius=minor_outer,
                    is_major=False,
                    label=None,
                    color="#666666",
                    stroke_width=0.8
                ))
            
            pos += self.minor_tick_interval
        
        return ticks
