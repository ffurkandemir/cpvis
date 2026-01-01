# Rendering Quality Checklist

## Current Visual Issues

### Label Layout
- **Dense region clutter**: Labels overlap in regions with many closely-spaced features
- **Leader line crossings**: Lines can cross center region and each other unnecessarily
- **Inconsistent spacing**: Minimum angular separation not always maintained
- **Font size variation**: Need consistent, readable font sizes across different label densities

### Stroke Weight Hierarchy  
- **Backbone dominance**: Reduced from 2.5px to 1.0px (recent improvement)
- **Region boundaries**: Reduced from 1.5px to 0.8px (recent improvement)
- **Feature outlines**: Currently 0.5px (appropriate)
- **Leader lines**: Need to ensure consistent thin strokes

### GC Content Track
- **Track confinement**: GC layer must stay within designated ring
- **Baseline clarity**: Need explicit baseline reference (mean or 0.5)
- **Opacity control**: Track should be visible but not overwhelming
- **Toggle capability**: Should be optionally disabled

### Legend
- **Spacing**: Could be more compact
- **Ordering**: Should be consistent across outputs
- **Toggle**: No current option to hide legend
- **Font sizing**: Needs to scale with output size

---

## Desired Outcomes

### Label System
- **No overlaps**: Clear collision avoidance with radial stacking
- **Density control**: Skip labels for features < N bp
- **Clean leaders**: Thin, consistent strokes that avoid center
- **Readable typography**: Single font family, minimum size threshold

### Visual Hierarchy
- **Clear layers**: Primary > separator > leader/tick stroke widths
- **Balanced prominence**: Features prominent, structure subtle
- **Consistent outlines**: All feature glyphs use same outline width
- **Clean boundaries**: IR/LSC/SSC marks clear but not overpowering

### GC Track
- **Controlled presentation**: Fills ring without artifacts
- **Clear baseline**: Visible reference line (dashed)
- **Adjustable opacity**: Default 0.3, configurable
- **Optional display**: Can be disabled via flag

### Legend & Export
- **Compact layout**: Tighter spacing, efficient use of space
- **Toggle capability**: Can be hidden for publication
- **Clean SVG**: Correct viewBox, scales properly
- **High-quality raster**: Configurable DPI (now default 600)

---

## Implementation Status

### Completed
- ✓ GC track geometry fix (proper polar closure)
- ✓ Track separation (5% gap between forward/reverse)
- ✓ Copy count suffix removal from labels
- ✓ Stroke weight reduction (backbone, regions, GC)
- ✓ Basic overlap detection and lane stacking
- ✓ PNG export DPI increased to 600

### In Progress
- Part 1: Documentation and language cleanup
- Part 2-6: Systematic improvements per master plan

### Planned
- Label density controls (min-bp, max-count)
- GC track toggles and baseline controls
- Legend toggle
- Comprehensive rendering tests
- Language gate enforcement
