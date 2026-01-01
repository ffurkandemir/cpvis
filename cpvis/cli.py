"""
Command-line interface for cpvis.

Subcommands:
- render: Generate circular map (default)
- validate: Parse and validate only
- report: Generate boundary report
- examples: Fetch example genomes
"""

import logging
import sys
from datetime import datetime
from pathlib import Path
from typing import Optional

import typer

from . import __version__
from .io import load_genome, ParseError
from .layout import CircularLayout, DEFAULT_WHITELIST
from .plastome import generate_boundary_report, detect_inverted_repeats, infer_lsc_ssc_from_ir, IRMode
from .render_svg import render_svg, convert_to_format

# Create main app with subcommands
app = typer.Typer(
    name="cpvis",
    help="Chloroplast genome circular map visualizer",
    add_completion=False,
)

# Subcommand apps
examples_app = typer.Typer(help="Fetch and manage example genomes")
app.add_typer(examples_app, name="examples")

logging.basicConfig(level=logging.INFO, format="%(levelname)s: %(message)s")
logger = logging.getLogger(__name__)

CITATION_TEXT = """
If you use cpvis in your research, please cite:

  cpvis: Chloroplast Genome Circular Map Visualizer
  Author: Furkan Demir
  https://github.com/ffurkandemir/cpvis

BibTeX:
  @software{cpvis,
    title = {cpvis: Chloroplast Genome Circular Map Visualizer},
    author = {Demir, Furkan},
    url = {https://github.com/ffurkandemir/cpvis},
    version = {0.1.0}
  }
"""


def version_callback(value: bool):
    if value:
        typer.echo(f"cpvis version {__version__}")
        raise typer.Exit()


def cite_callback(value: bool):
    if value:
        typer.echo(CITATION_TEXT)
        raise typer.Exit()


@app.command("render")
@app.command(hidden=True)
def render(
    input_path: Path = typer.Argument(..., help="Input file (GB/GBK), directory, or accession list (.txt)", exists=True),
    out: Optional[Path] = typer.Option(None, "--out", "-o", help="Output file (single) or directory (batch)"),
    outdir: Path = typer.Option(Path("outputs"), "--outdir", help="Output directory for batch mode"),
    gff: Optional[Path] = typer.Option(None, "--gff", help="GFF3 annotation file (for FASTA, single mode only)"),
    format: str = typer.Option("svg", "--format", "-f", help="Output format: svg, pdf, png, jpeg"),
    ir: str = typer.Option("auto", "--ir", help="IR mode: auto, annotation, detect, off"),
    gc_track: bool = typer.Option(True, "--gc-track", help="Show GC content track"),
    report: Optional[Path] = typer.Option(None, "--report", "-r", help="Boundary report TSV (single mode)"),
    report_json: bool = typer.Option(False, "--report-json", help="Generate JSON report in batch mode"),
    recursive: bool = typer.Option(False, "--recursive", help="Recursive search in directory mode"),
    pattern: str = typer.Option("*.gb,*.gbk,*.genbank", "--pattern", help="File patterns for directory mode (comma-separated)"),
    per_genome_dir: bool = typer.Option(False, "--per-genome-dir", help="Create subdirectory per genome in batch mode"),
    jobs: int = typer.Option(1, "--jobs", "-j", help="Number of parallel jobs (batch mode)"),
    timeout: int = typer.Option(15, "--timeout", help="Per-genome timeout in seconds (batch mode, default: 15)"),
    cache_dir: Optional[Path] = typer.Option(None, "--cache-dir", help="Cache directory for downloads (default: outdir/cache)"),
    no_download: bool = typer.Option(False, "--no-download", help="Skip download, use only cached files"),
    from_accessions: bool = typer.Option(False, "--from-accessions", help="Treat .txt as accession list"),
    force: bool = typer.Option(False, "--force", help="Force overwrite/re-download"),
    # Preflight validation options
    min_genome_length: int = typer.Option(10000, "--min-genome-length", help="Minimum genome length (bp) for preflight validation"),
    max_genome_length: int = typer.Option(2000000, "--max-genome-length", help="Maximum genome length (bp) for preflight validation"),
    skip_on_preflight_fail: bool = typer.Option(True, "--skip-on-preflight-fail/--no-skip-on-preflight-fail", help="Skip genomes that fail preflight validation"),
    salvage_on_invariant: bool = typer.Option(False, "--salvage-on-invariant", help="Attempt de novo detection when annotation invariants fail"),
    # Styling options
    label_whitelist: Optional[str] = typer.Option(None, "--label-whitelist", help="Genes to label"),
    label_whitelist_file: Optional[Path] = typer.Option(None, "--label-whitelist-file"),
    canvas_size: int = typer.Option(800, "--size", help="Canvas size in pixels"),
    dpi: int = typer.Option(300, "--dpi", help="DPI for raster formats (PNG, JPEG)"),
    title: Optional[str] = typer.Option(None, "--title"),
    preset: Optional[str] = typer.Option(None, "--preset", help="Figure preset: journal, a4, poster"),
    provenance: bool = typer.Option(False, "--provenance", help="Add provenance footer"),
    legend: bool = typer.Option(True, "--legend", help="Show legend"),
    validate_only: bool = typer.Option(False, "--validate-only", help="Only validate, no render"),
    dump_normalized: Optional[Path] = typer.Option(None, "--dump-normalized", help="Export normalized JSON"),
    dump_ir_candidates: Optional[Path] = typer.Option(None, "--dump-ir-candidates", help="Export IR debug info"),
    # Standardization options
    standardize_origin: bool = typer.Option(True, "--standardize-origin/--no-standardize-origin", help="Standardize origin: LSC at top, SSC at bottom"),
    label_mode: str = typer.Option("compact", "--label-mode", help="Label density: compact (default) or full"),
    gc_track_style: str = typer.Option("fill", "--gc-track-style", help="GC track style: fill (default) or line"),
    gc_window: int = typer.Option(500, "--gc-window", help="GC content sliding window size in bp"),
    gc_step: int = typer.Option(500, "--gc-step", help="GC content sliding window step size in bp"),
    gc_opacity: float = typer.Option(0.3, "--gc-opacity", help="GC track fill opacity (0.0-1.0)"),
    gc_baseline: str = typer.Option("mean", "--gc-baseline", help="GC baseline: mean or 0.5"),
    # Label layout and typography options (Part 2)
    label_min_bp: int = typer.Option(50, "--label-min-bp", help="Minimum feature length (bp) to receive label"),
    label_max_count: Optional[int] = typer.Option(None, "--label-max-count", help="Maximum number of labels per track"),
    label_font_size: Optional[float] = typer.Option(None, "--label-font-size", help="Override auto font size (5.5-9.0 px)"),
    leader_line_width: float = typer.Option(0.5, "--leader-line-width", help="Leader line stroke width"),
    center_label: str = typer.Option("organism", "--center-label", help="Center label: organism, accession, or both"),
    version: bool = typer.Option(False, "--version", callback=version_callback, is_eager=True),
    cite: bool = typer.Option(False, "--cite", callback=cite_callback, is_eager=True),
):
    """Generate circular map visualization. Supports single file or batch processing."""
    
    # 1. Batch Mode Check
    is_batch = False
    is_accession_list = from_accessions or (input_path.suffix.lower() == ".txt")
    
    if input_path.is_dir():
        is_batch = True
    elif is_accession_list:
        is_batch = True
        
    if is_batch:
        from .batch import BatchProcessor
        
        # Determine output directory
        output_directory = out if out else outdir
        
        # Determine cache directory
        effective_cache_dir = cache_dir if cache_dir else (output_directory / "cache")
        
        logger.info(f"Batch mode: processing {input_path}")
        processor = BatchProcessor(
            output_dir=output_directory,
            jobs=jobs,
            force=force,
            timeout=timeout,
            ir_mode=ir,
            per_genome_dir=per_genome_dir,
            cache_dir=effective_cache_dir,
            no_download=no_download,
            min_genome_length=min_genome_length,
            max_genome_length=max_genome_length,
            skip_on_preflight_fail=skip_on_preflight_fail,
            salvage_on_invariant=salvage_on_invariant,
        )
        
        if input_path.is_dir():
            # Parse patterns
            patterns = [p.strip() for p in pattern.split(",")]
            processor.add_from_directory(input_path, recursive=recursive, patterns=patterns)
        else:
            processor.add_from_list(input_path)
            
        processor.run(report_json=report_json)
        return

    # 2. Single File Mode
    try:
        input_file = input_path
        # Load genome
        logger.info(f"Loading {input_file}...")
        genome = load_genome(input_file, gff_path=gff)
        logger.info(f"Loaded: {genome.name}, {genome.length:,} bp, {len(genome.features)} features")
        
        # Validate
        from .validate import validate_genome
        validation = validate_genome(genome)
        
        if validation.warnings:
            for warn in validation.warnings[:5]:
                logger.warning(warn)
            if len(validation.warnings) > 5:
                logger.warning(f"... and {len(validation.warnings) - 5} more warnings")
        
        if dump_normalized:
            import json
            dump_normalized.parent.mkdir(parents=True, exist_ok=True)
            dump_normalized.write_text(json.dumps(validation.to_json(), indent=2))
            logger.info(f"Normalized data written to {dump_normalized}")
        
        if validate_only:
            print(validation.to_report())
            raise typer.Exit(0 if validation.is_valid else 1)
        
        # Apply preset
        if preset:
            from .presets import get_preset
            p = get_preset(preset)
            canvas_size = p.size_px
        
        # Parse IR mode
        ir_mode_map = {
            "auto": IRMode.AUTO,
            "annotation": IRMode.ANNOTATION,
            "detect": IRMode.DETECT,
            "off": IRMode.OFF,
        }
        ir_mode = ir_mode_map.get(ir.lower(), IRMode.AUTO)
        
        # Add detected regions to genome via helper (same logic as before)
        # Note: In batch mode, this is handled inside worker
        boundary_report = None
        if ir_mode in (IRMode.AUTO, IRMode.DETECT) and not genome.has_ir_annotation():
            logger.info("Attempting IR detection...")
            ir_result = detect_inverted_repeats(genome)
            if ir_result:
                ira, irb = ir_result
                genome.regions.append(ira)
                genome.regions.append(irb)
                lsc, ssc = infer_lsc_ssc_from_ir(genome.length, ira, irb)
                genome.regions.append(lsc)
                genome.regions.append(ssc)
                logger.info("IR regions detected and added")
            else:
                logger.warning("Could not detect IR regions")
        
        # Generate boundary report for standardization
        boundary_report = generate_boundary_report(genome, ir_mode=ir_mode)
        
        # Build whitelist
        whitelist = set(DEFAULT_WHITELIST)
        if label_whitelist:
            whitelist = set(g.strip() for g in label_whitelist.split(","))
        if label_whitelist_file and label_whitelist_file.exists():
            with open(label_whitelist_file) as f:
                for line in f:
                    gene = line.strip()
                    if gene and not gene.startswith("#"):
                        whitelist.add(gene)
        
        # Parse standardization options
        from .standardize import LabelMode, GCTrackStyle, CenterLabelMode
        
        label_mode_map = {"compact": LabelMode.COMPACT, "full": LabelMode.FULL}
        gc_style_map = {"line": GCTrackStyle.LINE, "fill": GCTrackStyle.FILL}
        center_label_map = {"organism": CenterLabelMode.ORGANISM, "accession": CenterLabelMode.ACCESSION, "both": CenterLabelMode.BOTH}
        
        parsed_label_mode = label_mode_map.get(label_mode.lower(), LabelMode.COMPACT)
        parsed_gc_style = gc_style_map.get(gc_track_style.lower(), GCTrackStyle.LINE)
        parsed_center_label = center_label_map.get(center_label.lower(), CenterLabelMode.ORGANISM)
        
        # Create layout with all configuration options
        layout_engine = CircularLayout(
            canvas_size=canvas_size, 
            whitelist=whitelist,
            standardize_origin=standardize_origin,
            label_mode=parsed_label_mode,
            gc_track_style=parsed_gc_style,
            gc_window=gc_window,
            gc_step=gc_step,
            gc_opacity=gc_opacity,
            gc_baseline=gc_baseline,
            label_min_bp=label_min_bp,
            label_max_count=label_max_count,
            label_font_size=label_font_size,
            leader_line_width=leader_line_width,
        )
        layout_result = layout_engine.layout(genome, show_gc=gc_track, boundary_report=boundary_report)
        
        # Render
        if out.suffix == "":
             # if user didn't specify extension, assume SVG
             out = out.with_suffix(".svg")
             
        svg_out = out if format.lower() == "svg" else out.with_suffix(".svg")
        
        # Determine center label title based on mode
        # Prefer organism name from GenBank metadata when available
        organism_name = genome.metadata.get("organism") if genome.metadata else None
        accession_name = genome.name
        
        # Check if organism name looks like a valid binomial name (Genus species)
        def is_binomial(name: str) -> bool:
            if not name:
                return False
            parts = name.strip().split()
            return len(parts) >= 2 and parts[0][0].isupper()
        
        if parsed_center_label == CenterLabelMode.ORGANISM:
            if title:
                display_title = title
            elif organism_name and is_binomial(organism_name):
                display_title = organism_name
            else:
                display_title = accession_name
        elif parsed_center_label == CenterLabelMode.ACCESSION:
            display_title = title or accession_name
        else:  # BOTH
            if title:
                display_title = title
            elif organism_name and is_binomial(organism_name):
                if accession_name and accession_name != organism_name:
                    display_title = f"{organism_name}\n{accession_name}"
                else:
                    display_title = organism_name
            else:
                display_title = accession_name
        
        # Add provenance footer if requested
        provenance_text = None
        if provenance:
            provenance_text = f"cpvis v{__version__} | {datetime.now().strftime('%Y-%m-%d')} | {input_file.name}"
        
        # Default style defaults to showing legend
        render_svg(layout_result, output_path=svg_out, title=display_title, 
                   length=genome.length, provenance=provenance_text, show_legend=legend)
        logger.info(f"SVG written to {svg_out}")
        
        # Convert if needed
        if format.lower() in ("pdf", "png", "jpeg", "jpg"):
            # Normalize jpg to jpeg
            fmt = "jpeg" if format.lower() == "jpg" else format.lower()
            final_out = out.with_suffix(f".{fmt}")
            convert_to_format(svg_out, final_out, fmt, dpi=dpi)
            logger.info(f"{fmt.upper()} written to {final_out}")
        
        # Update boundary report with standardization status
        if layout_engine.std_result and layout_engine.std_result.origin_standardized:
            boundary_report.origin_standardized = True
        
        # Boundary report and debug info
        if report or dump_ir_candidates:
            if report:
                report.parent.mkdir(parents=True, exist_ok=True)
                report.write_text(boundary_report.to_tsv())
                logger.info(f"Boundary report written to {report}")
            
            if dump_ir_candidates and boundary_report.ir_debug_json:
                import json
                dump_ir_candidates.parent.mkdir(parents=True, exist_ok=True)
                dump_ir_candidates.write_text(json.dumps(boundary_report.ir_debug_json, indent=2))
                logger.info(f"IR candidates debug info written to {dump_ir_candidates}")
    
    except ParseError as e:
        logger.error(f"Parse error: {e}")
        raise typer.Exit(1)
    except FileNotFoundError as e:
        logger.error(f"File not found: {e}")
        raise typer.Exit(1)
    except Exception as e:
        logger.error(f"Error: {e}")
        import traceback
        logger.debug(traceback.format_exc())
        raise typer.Exit(1)


@app.command("validate")
def validate_cmd(
    input_file: Path = typer.Argument(..., help="Input genome file", exists=True),
    gff: Optional[Path] = typer.Option(None, "--gff"),
    output: Optional[Path] = typer.Option(None, "--output", "-o", help="Save report to file"),
    json_output: bool = typer.Option(False, "--json", help="Output as JSON"),
):
    """Validate genome file without rendering."""
    from .validate import validate_genome
    import json
    
    try:
        genome = load_genome(input_file, gff_path=gff)
        result = validate_genome(genome)
        
        if json_output:
            output_text = json.dumps(result.to_json(), indent=2)
        else:
            output_text = result.to_report()
        
        if output:
            output.write_text(output_text)
            logger.info(f"Report written to {output}")
        else:
            print(output_text)
        
        raise typer.Exit(0 if result.is_valid else 1)
        
    except Exception as e:
        logger.error(f"Error: {e}")
        raise typer.Exit(1)


@app.command("report")
def report_cmd(
    input_file: Path = typer.Argument(..., help="Input genome file", exists=True),
    gff: Optional[Path] = typer.Option(None, "--gff"),
    output: Path = typer.Option(Path("boundaries.tsv"), "--output", "-o"),
    detect_ir: bool = typer.Option(False, "--detect-ir"),
):
    """Generate LSC/SSC/IR boundary report."""
    try:
        genome = load_genome(input_file, gff_path=gff)
        
        if detect_ir and not genome.has_ir_annotation():
            ir_result = detect_inverted_repeats(genome)
            if ir_result:
                ira, irb = ir_result
                genome.regions.extend([ira, irb])
                lsc, ssc = infer_lsc_ssc_from_ir(genome.length, ira, irb)
                genome.regions.extend([lsc, ssc])
        
        boundary_report = generate_boundary_report(genome)
        output.parent.mkdir(parents=True, exist_ok=True)
        output.write_text(boundary_report.to_tsv())
        
        print(f"Boundary report written to {output}")
        
    except Exception as e:
        logger.error(f"Error: {e}")
        raise typer.Exit(1)


@examples_app.command("list")
def examples_list():
    """List available example genomes."""
    from .examples import list_examples
    
    examples = list_examples()
    
    print("\nAvailable example genomes:\n")
    print(f"{'Key':<15} {'Accession':<15} {'Category':<12} {'Organism'}")
    print("-" * 70)
    
    for eg in examples:
        print(f"{eg['key']:<15} {eg['accession']:<15} {eg['category']:<12} {eg['organism']}")
    
    print("\nUsage: cpvis examples fetch <key> [--output-dir DIR]")


@examples_app.command("fetch")
def examples_fetch(
    key: str = typer.Argument(..., help="Example key or 'all'"),
    output_dir: Path = typer.Option(Path("examples/genomes"), "--output-dir", "-o"),
    email: str = typer.Option("ffurkandemir0@gmail.com", "--email", help="Email for NCBI"),
):
    """Fetch example genome(s) from NCBI."""
    from .examples import fetch_genome, fetch_all_examples, EXAMPLE_GENOMES
    
    if key.lower() == "all":
        paths = fetch_all_examples(output_dir, email)
        print(f"\nFetched {len(paths)} genomes to {output_dir}")
    elif key.lower() in EXAMPLE_GENOMES:
        path = fetch_genome(key, output_dir, email)
        print(f"\nFetched: {path}")
    else:
        # Try fetching by accession directly
        try:
            path = fetch_genome(key, output_dir, email)
            print(f"\nFetched: {path}")
        except Exception as e:
            print(f"Unknown key or accession failed: {key}")
            print(f"Error: {e}")
            print(f"Available: {', '.join(EXAMPLE_GENOMES.keys())}, or 'all'")
            raise typer.Exit(1)


# For backwards compatibility: direct invocation
def main():
    app()


if __name__ == "__main__":
    app()
