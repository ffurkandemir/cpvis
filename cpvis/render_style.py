"""
Visual style configuration for rendering.

Defines stroke weight hierarchy and rendering parameters.
"""

from dataclasses import dataclass


@dataclass
class RenderStyle:
    """Visual style configuration for rendering hierarchy."""
    
    # Stroke widths (Part 3: hierarchy)
    backbone_stroke_width: float = 1.0      # Primary circle boundary
    region_stroke_width: float = 0.8        # Region boundaries (LSC/SSC/IR)
    separator_stroke_width: float = 0.8     # Track separators
    feature_outline_width: float = 0.5      # Gene/feature outlines
    leader_stroke_width: float = 0.5        # Leader lines
    tick_stroke_width: float = 0.8          # Boundary tick markers
    
    # GC track (Part 4)
    gc_opacity: float = 0.3                 # GC fill opacity
    gc_baseline: str = "mean"               # "mean" or "0.5"
    gc_stroke_width: float = 0.5            # GC track stroke
    
    # Legend (Part 5)
    legend_line_spacing: float = 12.0       # Pixels between legend items
    legend_box_size: float = 10.0           # Legend color box size
    legend_stroke_width: float = 0.3        # Legend box outline
    
    # Typography
    font_family: str = "Arial, sans-serif"
    min_font_size: float = 5.5              # Minimum readable size
    max_font_size: float = 9.0              # Maximum size


# Default style instance
DEFAULT_STYLE = RenderStyle()
