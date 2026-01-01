## Rendering Style Guide

### Visual Layers and Tracks

The circular map is organized into concentric layers from outside to inside:

1. **Region Bands** (outermost, 0.96-1.00 radius)
   - LSC/SSC/IR structural regions
   - Color-coded with boundary markers
   - Confidence indicators for detected regions

2. **Forward Strand Track** (0.86-0.94 radius)
   - CDS features as arrows (pointing clockwise)
   - tRNA/rRNA as rectangular blocks
   - 8% width for clear visibility

3. **Visual Gap** (0.81-0.86, 5% of radius)
   - Clear separation between strand tracks

4. **Reverse Strand Track** (0.75-0.81 radius)
   - CDS features as arrows (pointing counter-clockwise)
   - tRNA/rRNA as rectangular blocks
   - 6% width

5. **GC Content Track** (0.50-0.70 radius, optional)
   - Sliding window GC deviation from baseline
   - Filled area with controlled opacity
   - Toggle with `--gc-track on/off`

6. **Labels** (1.08 radius, external)
   - Deduplicated gene names
   - Leader lines to features
   - Collision avoidance with radial stacking

### Design Goals

**Readability First**
- Annotations are visually prominent
- Structural elements recede to supporting role
- Clear strand separation prevents visual merging

**Consistent Hierarchy**
- Feature fills: Color-coded by function
- Stroke weights: Backbone (1.0px) > Regions (0.8px) > Features (0.5px) > Leaders (0.5px)
- Typography: Single font family (Arial), minimum 5.5px

**Controlled Density**
- Label collision avoidance with minimum angular separation
- Overlapping features use lane stacking within tracks
- GC track confined to designated ring

**Publication Ready**
- Default 600 DPI for PNG export
- Deterministic output (same input → identical SVG)
- Clean SVG with correct viewBox for scaling

### Color Palette

Features are color-coded by functional category:

| Category | Color | Notes |
|----------|-------|-------|
| Photosystem I | Blue-gray | psa genes |
| Photosystem II | Light blue | psb genes |
| Cytochrome | Purple-gray | pet genes |
| ATP synthase | Teal | atp genes |
| NADH dehydrogenase | Gray-green | ndh genes |
| RubisCO | Green | rbcL |
| RNA polymerase | Pink-gray | rpo genes |
| Ribosomal SSU | Salmon | rps genes |
| Ribosomal LSU | Coral | rpl genes |
| Transfer RNAs | Yellow-orange | All tRNAs |
| Ribosomal RNAs | Light orange | rrn genes |
| clpP, matK | Olive | Specific genes |
| Hypothetical | Beige | ycf genes |
| Other proteins | Light gray | Remaining CDS |

All colors are selected for colorblind accessibility and maintain distinction in grayscale.

### Customization

Control visual density and appearance:

```bash
# Adjust label density (future)
cpvis render input.gb --label-min-bp 200 --label-max-count 50

# GC track control (future)
cpvis render input.gb --gc-track off
cpvis render input.gb --gc-opacity 0.5 --gc-baseline mean

# Export quality
cpvis render input.gb --format png  # Uses 600 DPI default
cpvis render input.gb --dpi 300     # Custom DPI

# Legend control (future)
cpvis render input.gb --legend off
```

### Output Formats

- **SVG**: Scalable vector, opens in browsers and vector editors
- **PNG**: High-resolution raster (600 DPI default)
- **PDF**: Vector format for publications (if cairosvg installed)
- **JPEG**: Compressed raster (if Pillow installed)

All formats maintain the same visual hierarchy and deterministic rendering.
