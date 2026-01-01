"""
SVG renderer for circular genome maps.
Implements cpvis default style.
"""

import math
from pathlib import Path
from typing import Optional

from svgwrite import Drawing
from svgwrite.container import Group
from svgwrite.path import Path as SvgPath
from svgwrite.shapes import Circle, Line
from svgwrite.text import Text

from .layout import ArcElement, LayoutResult, LineElement, TickElement, angle_to_xy, FUNCTIONAL_CATEGORIES
from .model import Strand


def render_svg(
    layout_result: LayoutResult,
    output_path: Optional[Path] = None,
    title: Optional[str] = None,
    length: Optional[int] = None,
    provenance: Optional[str] = None,
    show_legend: bool = True,
) -> str:
    """Render a layout result to SVG with cpvis default style.
    
    Args:
        layout_result: Layout with all elements positioned
        output_path: Optional path to write SVG file
        title: Genome name/organism for center text
        length: Genome length in bp
        provenance: Optional footer text
        show_legend: Whether to show functional legend
    """
    dwg = Drawing(size=(f"{layout_result.width}px", f"{layout_result.height}px"),
                  viewBox=f"0 0 {layout_result.width} {layout_result.height}")
    
    font_family = "Arial, sans-serif"
    
    dwg.defs.add(dwg.style(".region{opacity:0.7}.feature{transition:opacity 0.2s}.feature:hover{opacity:0.8}"))
    
    cx, cy = layout_result.center_x, layout_result.center_y
    
    # Background (Clean White)
    dwg.add(dwg.rect(insert=(0, 0), size=(layout_result.width, layout_result.height), fill="white"))
    
    # GC content (Inner Ring) - filled area/band style
    if layout_result.gc_path:
        gc_grp = Group(id="gc-content")
        # GC Baseline circle - 50% reference line
        center_r = 0.59 * (min(layout_result.width, layout_result.height) / 2 - 80)
        gc_grp.add(Circle(center=(cx, cy), r=center_r, fill="none", stroke="#CCCCCC", stroke_width=0.5, stroke_dasharray="3,2"))
        # GC Track - filled area with subtle color
        gc_path_elt = SvgPath(
            d=layout_result.gc_path, 
            fill="#5B9BD5",  # Soft blue fill
            stroke="#5B9BD5",  # Blue stroke for definition
            stroke_width=0.5,  # Reduced for lighter appearance
            class_="gc-track"
        )
        # Apply opacity from configuration
        gc_opacity = getattr(layout_result, 'gc_opacity', 0.3)
        gc_path_elt["fill-opacity"] = str(gc_opacity)
        gc_grp.add(gc_path_elt)
        dwg.add(gc_grp)
    
    # Quadripartite Regions (LSC/SSC/IRa/IRb)
    region_grp = Group(id="quadripartite-regions")
    
    # Use the new regions_info if available for better rendering control
    if layout_result.regions_available and layout_result.regions_info:
        # Calculate radii for region band
        max_radius = min(layout_result.width, layout_result.height) / 2 - 80
        inner_r = 0.96 * max_radius
        outer_r = 1.00 * max_radius
        
        for region_info in layout_result.regions_info:
            # Create arc path for region segment
            path = _region_arc_path(
                region_info.start_angle, 
                region_info.end_angle,
                inner_r, outer_r, cx, cy
            )
            
            # Styling based on confidence
            path_kwargs = {
                "d": path,
                "fill": region_info.color,
                "stroke": "#333333",
                "stroke_width": 0.8,  # Reduced from 1.5 for subtlety
                "class_": "region-segment",
            }
            if region_info.is_inferred and region_info.confidence in ("low", "medium"):
                path_kwargs["stroke_dasharray"] = "4,2"  # Dashed for inferred/uncertain
            
            region_elt = SvgPath(**path_kwargs)
            region_elt.set_desc(title=f"{region_info.name} region")
            region_grp.add(region_elt)
            
            # Region label at midpoint
            mid_angle = _calc_mid_angle(region_info.start_angle, region_info.end_angle)
            label_r = (inner_r + outer_r) / 2
            lx, ly = angle_to_xy(mid_angle, label_r, cx, cy)
            
            # Add suffix for inferred regions if low confidence
            label_text = region_info.name
            if region_info.is_inferred and region_info.confidence == "low":
                label_text = f"{region_info.name}*"
            
            region_grp.add(Text(
                label_text, 
                insert=(lx, ly), 
                text_anchor="middle", 
                dominant_baseline="middle",
                font_size="9px", 
                font_family=font_family, 
                font_weight="bold", 
                fill="#333333"
            ))
        
        # Add boundary tick marks between regions
        _add_boundary_ticks(region_grp, layout_result.regions_info, inner_r, outer_r, cx, cy)
        
    else:
        # Fallback: render from arcs (legacy path)
        seen_region_labels = set()
        sorted_arcs = sorted(layout_result.arcs, key=lambda a: (a.end_angle - a.start_angle) if a.end_angle > a.start_angle else (360 - a.start_angle + a.end_angle), reverse=True)
        
        for arc in sorted_arcs:
            if arc.category == "region":
                path = _arc_to_path(arc, cx, cy)
                region_grp.add(SvgPath(d=path, fill=arc.color, stroke=arc.stroke_color or "none", stroke_width=arc.stroke_width))
                
                if arc.label and arc.label not in seen_region_labels:
                    mid_angle = (arc.start_angle + arc.end_angle) / 2
                    label_r = (arc.inner_radius + arc.outer_radius) / 2
                    lx, ly = angle_to_xy(mid_angle, label_r, cx, cy)
                    region_grp.add(Text(arc.label, insert=(lx, ly), text_anchor="middle", dominant_baseline="middle",
                                       font_size="9px", font_family=font_family, font_weight="bold", fill="#555555"))
                    seen_region_labels.add(arc.label)
                
    dwg.add(region_grp)
    
    # Backbone circle (thick ring between gene tracks)
    if layout_result.backbone_radius > 0:
        backbone_grp = Group(id="backbone")
        backbone_grp.add(Circle(
            center=(cx, cy), 
            r=layout_result.backbone_radius, 
            fill="none", 
            stroke="#2C2C2C",  # Dark gray
            stroke_width=1.0,  # Reduced from 2.5 for less dominance
            class_="backbone-ring"
        ))
        dwg.add(backbone_grp)
    
    # Scale ticks (minor and major)
    if layout_result.ticks:
        tick_grp = Group(id="scale-ticks")
        for tick in layout_result.ticks:
            # Calculate tick line endpoints
            x1, y1 = angle_to_xy(tick.angle, tick.inner_radius, cx, cy)
            x2, y2 = angle_to_xy(tick.angle, tick.outer_radius, cx, cy)
            
            tick_class = "major-tick" if tick.is_major else "minor-tick"
            tick_grp.add(Line(
                start=(x1, y1), 
                end=(x2, y2), 
                stroke=tick.color, 
                stroke_width=tick.stroke_width,
                class_=tick_class
            ))
            
            # Add label for major ticks (positioned outside backbone)
            if tick.is_major and tick.label:
                label_r = tick.outer_radius + 12
                lx, ly = angle_to_xy(tick.angle, label_r, cx, cy)
                
                # Rotate text to be readable
                rotation = tick.angle - 90
                if 90 < tick.angle < 270:
                    rotation += 180
                
                tick_grp.add(Text(
                    tick.label, 
                    insert=(lx, ly), 
                    text_anchor="middle", 
                    dominant_baseline="middle",
                    font_size="7px", 
                    font_family=font_family, 
                    fill="#666666",
                    class_="tick-label",
                    transform=f"rotate({rotation}, {lx}, {ly})"
                ))
        dwg.add(tick_grp)
    
    # Features
    feat_grp = Group(id="features")
    for arc in layout_result.arcs:
        if arc.category == "region" or arc.feature_type is None:
            continue
        path = _arrow_arc_to_path(arc, cx, cy) if arc.is_arrow else _arc_to_path(arc, cx, cy)
        
        elt = SvgPath(d=path, fill=arc.color, stroke=arc.stroke_color or "black", stroke_width=arc.stroke_width)
        elt.set_desc(title=f"{arc.label} ({arc.feature_type.value})")
        feat_grp.add(elt)
    dwg.add(feat_grp)
    
    # Leader lines
    line_grp = Group(id="leader-lines")
    for line in layout_result.lines:
        line_grp.add(Line(start=(line.x1, line.y1), end=(line.x2, line.y2), 
                          stroke=line.color, stroke_width=line.stroke_width))
    dwg.add(line_grp)
    
    # Labels
    label_grp = Group(id="labels")
    for label in layout_result.labels:
        lx, ly = angle_to_xy(label.angle, label.radius, cx, cy)
        label_grp.add(Text(label.text, insert=(lx, ly), text_anchor=label.anchor, dominant_baseline="middle",
                          font_size=f"{label.font_size}px", font_family=font_family, fill=label.color,
                          transform=f"rotate({label.rotation}, {lx}, {ly})"))
    dwg.add(label_grp)
    
    # Center Text Block
    if title:
        # 1. Organism Name (Italic, Bold)
        dwg.add(Text(title, insert=(cx, cy - 15), text_anchor="middle", 
                    font_size="16px", font_family=font_family, font_weight="bold", font_style="italic", fill="#000000"))
        # 2. "chloroplast genome"
        dwg.add(Text("chloroplast genome", insert=(cx, cy + 5), text_anchor="middle", 
                    font_size="12px", font_family=font_family, fill="#333333"))
        # 3. Length
        if length:
            dwg.add(Text(f"{length:,} bp", insert=(cx, cy + 25), text_anchor="middle", 
                        font_size="12px", font_family=font_family, fill="#333333"))
    
    # Provenance footer
    if provenance:
        dwg.add(Text(provenance, insert=(cx, layout_result.height - 10), text_anchor="middle",
                    font_size="8px", font_family=font_family, fill="#999999"))
    
    # Functional Legend (Bottom Left)
    if show_legend:
        legend_grp = Group(id="legend")
        legend_x = 20
        legend_y = layout_result.height - 235  # Adjusted for GC content entry
        
        # Standard style requires specific order, provided by FUNCTIONAL_CATEGORIES iteration order
        for i, (key, info) in enumerate(FUNCTIONAL_CATEGORIES.items()):
            label = info["label"]
            color = info["color"]
            
            y_offset = legend_y + i * 14
            legend_grp.add(dwg.rect(insert=(legend_x, y_offset), size=(10, 10), fill=color, stroke="#666666", stroke_width=0.3))
            legend_grp.add(Text(label, insert=(legend_x + 18, y_offset + 9), 
                               font_size="9px", font_family=font_family, fill="#333333"))
        
        # Add GC content legend entry (if GC track is shown)
        if layout_result.gc_path:
            gc_y_offset = legend_y + len(FUNCTIONAL_CATEGORIES) * 14
            gc_rect = dwg.rect(insert=(legend_x, gc_y_offset), size=(10, 10), 
                               fill="#5B9BD5", stroke="#5B9BD5", stroke_width=0.3)
            gc_rect["fill-opacity"] = "0.3"
            legend_grp.add(gc_rect)
            legend_grp.add(Text("GC content", insert=(legend_x + 18, gc_y_offset + 9), 
                               font_size="9px", font_family=font_family, fill="#333333"))
        
        dwg.add(legend_grp)
    
    svg_content = dwg.tostring()
    if output_path:
        Path(output_path).parent.mkdir(parents=True, exist_ok=True)
        Path(output_path).write_text(svg_content)
    return svg_content


def _arc_to_path(arc: ArcElement, cx: float, cy: float) -> str:
    """Convert arc to SVG donut slice path."""
    # Normalize angles to 0-360 range
    start = arc.start_angle % 360
    end = arc.end_angle % 360
    
    # Calculate arc span (handle wrap-around)
    diff = end - start
    if diff <= 0:
        diff += 360
    
    # Clamp to max 359.9° to avoid full circle issues
    if diff >= 360:
        diff = 359.9
        end = (start + diff) % 360
    
    s_rad, e_rad = math.radians(start - 90), math.radians(end - 90)
    osx, osy = cx + arc.outer_radius * math.cos(s_rad), cy + arc.outer_radius * math.sin(s_rad)
    oex, oey = cx + arc.outer_radius * math.cos(e_rad), cy + arc.outer_radius * math.sin(e_rad)
    isx, isy = cx + arc.inner_radius * math.cos(s_rad), cy + arc.inner_radius * math.sin(s_rad)
    iex, iey = cx + arc.inner_radius * math.cos(e_rad), cy + arc.inner_radius * math.sin(e_rad)
    
    la = 1 if diff > 180 else 0
    
    return f"M {osx:.2f} {osy:.2f} A {arc.outer_radius:.2f} {arc.outer_radius:.2f} 0 {la} 1 {oex:.2f} {oey:.2f} L {iex:.2f} {iey:.2f} A {arc.inner_radius:.2f} {arc.inner_radius:.2f} 0 {la} 0 {isx:.2f} {isy:.2f} Z"


def _arrow_arc_to_path(arc: ArcElement, cx: float, cy: float) -> str:
    """Convert arc to arrow-shaped path."""
    # Normalize angles to 0-360 range
    start = arc.start_angle % 360
    end = arc.end_angle % 360
    
    # Calculate arc span
    diff = end - start
    if diff <= 0:
        diff += 360
    
    # Clamp to max 359.9° to avoid full circle issues
    if diff >= 360:
        diff = 359.9
        end = (start + diff) % 360
    
    if diff < 3:
        return _arc_to_path(arc, cx, cy)
    
    arrow_angle = min(2.0, diff * 0.2)
    mid_r = (arc.inner_radius + arc.outer_radius) / 2
    
    if arc.strand == Strand.FORWARD:
        body_end = end - arrow_angle
        if body_end < 0:
            body_end += 360
        s_rad = math.radians(start - 90)
        be_rad = math.radians(body_end - 90)
        t_rad = math.radians(end - 90)
        osx, osy = cx + arc.outer_radius * math.cos(s_rad), cy + arc.outer_radius * math.sin(s_rad)
        obex, obey = cx + arc.outer_radius * math.cos(be_rad), cy + arc.outer_radius * math.sin(be_rad)
        isx, isy = cx + arc.inner_radius * math.cos(s_rad), cy + arc.inner_radius * math.sin(s_rad)
        ibex, ibey = cx + arc.inner_radius * math.cos(be_rad), cy + arc.inner_radius * math.sin(be_rad)
        tx, ty = cx + mid_r * math.cos(t_rad), cy + mid_r * math.sin(t_rad)
        ba = body_end - start
        if ba <= 0:
            ba += 360
        la = 1 if ba > 180 else 0
        return f"M {osx:.2f} {osy:.2f} A {arc.outer_radius:.2f} {arc.outer_radius:.2f} 0 {la} 1 {obex:.2f} {obey:.2f} L {tx:.2f} {ty:.2f} L {ibex:.2f} {ibey:.2f} A {arc.inner_radius:.2f} {arc.inner_radius:.2f} 0 {la} 0 {isx:.2f} {isy:.2f} Z"
    else:
        body_start = start + arrow_angle
        if body_start >= 360:
            body_start -= 360
        t_rad = math.radians(start - 90)
        bs_rad = math.radians(body_start - 90)
        e_rad = math.radians(end - 90)
        tx, ty = cx + mid_r * math.cos(t_rad), cy + mid_r * math.sin(t_rad)
        obsx, obsy = cx + arc.outer_radius * math.cos(bs_rad), cy + arc.outer_radius * math.sin(bs_rad)
        ibsx, ibsy = cx + arc.inner_radius * math.cos(bs_rad), cy + arc.inner_radius * math.sin(bs_rad)
        oex, oey = cx + arc.outer_radius * math.cos(e_rad), cy + arc.outer_radius * math.sin(e_rad)
        iex, iey = cx + arc.inner_radius * math.cos(e_rad), cy + arc.inner_radius * math.sin(e_rad)
        ba = end - body_start
        if ba <= 0:
            ba += 360
        la = 1 if ba > 180 else 0
        return f"M {tx:.2f} {ty:.2f} L {obsx:.2f} {obsy:.2f} A {arc.outer_radius:.2f} {arc.outer_radius:.2f} 0 {la} 1 {oex:.2f} {oey:.2f} L {iex:.2f} {iey:.2f} A {arc.inner_radius:.2f} {arc.inner_radius:.2f} 0 {la} 0 {ibsx:.2f} {ibsy:.2f} Z"


def convert_to_format(svg_path: Path, output_path: Path, fmt: str, dpi: int = 600):
    """Convert SVG to PDF/PNG/JPEG.
    
    Args:
        svg_path: Path to input SVG file
        output_path: Path for output file
        fmt: Output format ('pdf', 'png', 'jpeg')
        dpi: Resolution for raster formats (default 600 for high quality)
    """
    fmt = fmt.lower()
    
    # For PNG and PDF, use cairosvg
    if fmt in ('pdf', 'png'):
        try:
            import cairosvg
        except ImportError:
            raise ImportError(f"cairosvg required for {fmt} output. Install with: pip install cpvis[pdf]")
        
        if fmt == 'pdf':
            cairosvg.svg2pdf(url=str(svg_path), write_to=str(output_path))
        else:  # png
            cairosvg.svg2png(url=str(svg_path), write_to=str(output_path), dpi=dpi)
    
    # For JPEG, convert via PNG using Pillow
    elif fmt == 'jpeg':
        try:
            import cairosvg
            from PIL import Image
            import io
        except ImportError as e:
            missing = []
            try:
                import cairosvg
            except ImportError:
                missing.append("cairosvg")
            try:
                from PIL import Image
            except ImportError:
                missing.append("pillow")
            raise ImportError(
                f"JPEG export requires: {', '.join(missing)}. "
                f"Install with: pip install cpvis[jpeg]"
            )
        
        # Convert SVG to PNG in memory, then to JPEG
        png_data = cairosvg.svg2png(url=str(svg_path), dpi=dpi)
        img = Image.open(io.BytesIO(png_data))
        
        # Convert RGBA to RGB (JPEG doesn't support transparency)
        if img.mode == 'RGBA':
            # Create white background
            background = Image.new('RGB', img.size, (255, 255, 255))
            background.paste(img, mask=img.split()[3])  # Use alpha channel as mask
            img = background
        elif img.mode != 'RGB':
            img = img.convert('RGB')
        
        img.save(str(output_path), 'JPEG', quality=95, dpi=(dpi, dpi))
    
    else:
        raise ValueError(f"Unsupported format: {fmt}. Supported: pdf, png, jpeg")


def _calc_mid_angle(start_angle: float, end_angle: float) -> float:
    """Calculate midpoint angle, handling wrap-around."""
    if end_angle < start_angle:
        # Wraps around 360
        span = (360 - start_angle) + end_angle
        mid = start_angle + span / 2
        if mid >= 360:
            mid -= 360
        return mid
    return (start_angle + end_angle) / 2


def _region_arc_path(start_angle: float, end_angle: float, 
                     inner_r: float, outer_r: float,
                     cx: float, cy: float) -> str:
    """Generate SVG path for a region arc segment."""
    # Handle wrap-around
    if end_angle < start_angle:
        end_angle += 360
    
    span = end_angle - start_angle
    large_arc = 1 if span > 180 else 0
    
    # Calculate points
    inner_start = angle_to_xy(start_angle, inner_r, cx, cy)
    inner_end = angle_to_xy(end_angle % 360, inner_r, cx, cy)
    outer_start = angle_to_xy(start_angle, outer_r, cx, cy)
    outer_end = angle_to_xy(end_angle % 360, outer_r, cx, cy)
    
    # Path: outer arc clockwise, then inner arc counter-clockwise
    path = (
        f"M {outer_start[0]:.2f} {outer_start[1]:.2f} "
        f"A {outer_r:.2f} {outer_r:.2f} 0 {large_arc} 1 {outer_end[0]:.2f} {outer_end[1]:.2f} "
        f"L {inner_end[0]:.2f} {inner_end[1]:.2f} "
        f"A {inner_r:.2f} {inner_r:.2f} 0 {large_arc} 0 {inner_start[0]:.2f} {inner_start[1]:.2f} "
        f"Z"
    )
    return path


def _add_boundary_ticks(group, regions_info, inner_r: float, outer_r: float, 
                        cx: float, cy: float):
    """Add boundary tick marks between region segments."""
    from svgwrite.shapes import Line
    
    tick_extend_in = 8   # Extend inward
    tick_extend_out = 4  # Extend outward
    
    # Collect all boundary angles
    boundary_angles = []
    for region in regions_info:
        boundary_angles.append(region.start_angle)
    
    # Remove duplicates and sort
    boundary_angles = sorted(set(boundary_angles))
    
    for angle in boundary_angles:
        # Calculate tick line endpoints
        inner_point = angle_to_xy(angle, inner_r - tick_extend_in, cx, cy)
        outer_point = angle_to_xy(angle, outer_r + tick_extend_out, cx, cy)
        
        group.add(Line(
            start=inner_point,
            end=outer_point,
            stroke="#1A1A1A",
            stroke_width=0.8  # Reduced for cleaner boundaries
        ))
