"""
Figure presets for cpvis default style.
"""

from dataclasses import dataclass


@dataclass
class FigurePreset:
    """Preset configuration for figure output."""
    name: str
    size_mm: int        # Size in millimeters
    size_px: int        # Size in pixels
    dpi: int
    font_scale: float
    stroke_scale: float


# Figure size presets for standard output
FIGURE_PRESETS = {
    "default": FigurePreset(
        name="default",
        size_mm=180,
        size_px=800,
        dpi=150,
        font_scale=1.0,
        stroke_scale=1.0,
    ),
    "journal": FigurePreset(
        name="journal",
        size_mm=180,
        size_px=2126,  # 180mm at 300dpi
        dpi=300,
        font_scale=1.2,
        stroke_scale=1.5,
    ),
    "a4": FigurePreset(
        name="a4",
        size_mm=200,
        size_px=2362,  # 200mm at 300dpi
        dpi=300,
        font_scale=1.3,
        stroke_scale=1.5,
    ),
    "poster": FigurePreset(
        name="poster",
        size_mm=300,
        size_px=3543,  # 300mm at 300dpi
        dpi=300,
        font_scale=1.8,
        stroke_scale=2.0,
    ),
    "square": FigurePreset(
        name="square",
        size_mm=150,
        size_px=800,
        dpi=136,
        font_scale=1.0,
        stroke_scale=1.0,
    ),
}


def get_preset(name: str) -> FigurePreset:
    """Get a figure preset by name."""
    if name not in FIGURE_PRESETS:
        raise ValueError(f"Unknown preset: {name}. Available: {list(FIGURE_PRESETS.keys())}")
    return FIGURE_PRESETS[name]
