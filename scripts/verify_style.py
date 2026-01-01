"""
Regression Test Suite for Publication-Style Visualization.
Verifies colors, labels, and IR detection logic across 5 genomes.
"""

import sys
import logging
import re
from pathlib import Path

# Add project root to path
sys.path.insert(0, str(Path(__file__).parent.parent))

from cpvis.io.genbank import parse_genbank
from cpvis.ir_detect import detect_inverted_repeats_enhanced
from cpvis.render_svg import render_svg
from cpvis.layout import CircularLayout

logging.basicConfig(level=logging.INFO)
logger = logging.getLogger("verify")

TEST_GENOMES = [
    "NC_000932", # Arabidopsis
    "NC_001320", # Rice
    "NC_001666", # Maize (has wraps)
    "NC_001879", # Spinacia
    "NC_002202", # Daucus
]

# Standard hex codes used for validation
STYLE_HEXES = {
    "Photosystem I": "#02662E",
    "RubisCO large": "#21A131",
    "ATP synthase": "#97BE0E",
    "Ribosomal RNAs": "#E3021D"
}

def verify_genome(accession):
    logger.info(f"--- Verifying {accession} ---")
    
    # 1. Locate file
    paths = [
        Path(f"test_output_5/downloads/{accession}.gbk"),
        Path(f"examples/genomes/{accession}.gbk"),
        Path(f"{accession}.gbk")
    ]
    gbk_path = next((p for p in paths if p.exists()), None)
    
    if not gbk_path:
        found = list(Path(".").rglob(f"{accession}*.gbk"))
        if found: gbk_path = found[0]
        
    if not gbk_path:
        logger.error(f"Could not find GBK for {accession}")
        return False

    # 2. Parse
    genome = parse_genbank(gbk_path)
    rrna_stats = genome.metadata.get("rrna_stats", {})
    logger.info(f"rRNA Stats: {rrna_stats}")
    
    # 3. IR Detection
    ir_res = detect_inverted_repeats_enhanced(genome)
    logger.info(f"IR Detection: {ir_res.success} (Method: {ir_res.method_used})")
    
    if not ir_res.success:
        logger.error(f"FAILURE: IR detection failed completely. {ir_res.notes}")
        return False

    # 4. Render SVG (Check Colors & Labels)
    layout = CircularLayout()
    l_res = layout.layout(genome)
    
    svg_content = render_svg(l_res, title=accession, length=genome.length, show_legend=True)
    
    # Check Hex Codes
    for label, color in STYLE_HEXES.items():
        if color.lower() not in svg_content.lower() and color.upper() not in svg_content.upper():
             logger.error(f"FAILURE: Missing color {color} for {label}")
             return False
    
    # Check Region Labels (Deduplication)
    lsc_count = len(re.findall(r">LSC<", svg_content))
    if lsc_count != 1:
        logger.error(f"FAILURE: LSC label appears {lsc_count} times, expected 1.")
        return False
            
    logger.info("PASS")
    return True

def main():
    success_count = 0
    for acc in TEST_GENOMES:
        if verify_genome(acc):
            success_count += 1
            
    logger.info(f"Summary: {success_count}/{len(TEST_GENOMES)} passed")
    if success_count == len(TEST_GENOMES):
        sys.exit(0)
    else:
        sys.exit(1)

if __name__ == "__main__":
    main()
