"""
Color palette for chloroplast genome visualization.

Colorblind-friendly palette with low saturation tones designed for clarity and accessibility.
All colors are carefully selected to ensure visual distinction across different types of color vision.
"""

# Single consistent color palette
CPVIS_PALETTE = {
    # === Structural Regions ===
    "LSC": "#F0F0F0",      # Light gray - Large Single Copy
    "SSC": "#D8D8D8",      # Medium gray - Small Single Copy
    "IRa": "#C5D9E8",      # Soft blue - Inverted Repeat A
    "IRb": "#C5D9E8",      # Soft blue - Inverted Repeat B
    
    # === Functional Categories (Colorblind-Friendly) ===
    # Photosynthesis complex colors - green spectrum
    "photosystem_i": "#02662E",          # Dark green - psa genes
    "photosystem_ii": "#348928",         # Medium green - psb genes
    "cytochrome": "#6EC529",             # Light green - pet genes
    "atp_synthase": "#97BE0E",           # Yellow-green - atp genes
    "rubisco": "#21A131",                # Medium green - rbcL
    
    # NADH dehydrogenase - blue spectrum
    "nadh_dehydrogenase": "#005F7F",     # Dark blue - ndh genes
    
    # RNA polymerase - distinct blue
    "rna_polymerase": "#005F99",         # Blue - rpo genes
    
    # Ribosomal proteins - cyan/teal spectrum
    "ribosomal_ssu": "#017F92",          # Teal - rps genes (small subunit)
    "ribosomal_lsu": "#0188A8",          # Cyan - rpl genes (large subunit)
    
    # Other proteins - gray spectrum
    "clpp": "#7F7F7F",                   # Medium gray - clpP protease
    "other_proteins": "#7F7F7F",         # Medium gray - other coding
    "hypothetical": "#A9A9A9",           # Light gray - hypothetical/conserved
    
    # RNA genes - red/orange spectrum (distinct from proteins)
    "ribosomal_rna": "#E3021D",          # Red - rrn genes
    "transfer_rna": "#F8534C",           # Coral - trn genes
    
    # === Visual Elements ===
    "gc_track": "#5B9BD5",               # Soft blue - GC content
    "gc_baseline": "#E0E0E0",            # Light gray - 50% baseline
    "label_text": "#2C2C2C",             # Dark gray - feature labels
    "title_text": "#1A1A1A",             # Almost black - title
    "backbone": "#DDDDDD",               # Light gray - circular backbone
    "tick_marks": "#999999",             # Medium gray - position ticks
    
    # === Background ===
    "background": "#FFFFFF",             # White - canvas background
}

# Category mapping rules for feature classification
CATEGORY_MAPPING = {
    # Photosystem I
    "psa": "photosystem_i",
    
    # Photosystem II
    "psb": "photosystem_ii",
    
    # Cytochrome b/f complex
    "pet": "cytochrome",
    
    # ATP synthase
    "atp": "atp_synthase",
    
    # RubisCO
    "rbcl": "rubisco",
    
    # NADH dehydrogenase
    "ndh": "nadh_dehydrogenase",
    
    # RNA polymerase
    "rpo": "rna_polymerase",
    
    # Ribosomal proteins
    "rps": "ribosomal_ssu",
    "rpl": "ribosomal_lsu",
    
    # Protease
    "clpp": "clpp",
    
    # RNA genes
    "rrn": "ribosomal_rna",
    "trn": "transfer_rna",
}

def get_color_for_category(gene_name: str, feature_type: str = "CDS") -> str:
    """
    Get color for a feature based on its name and type.
    
    Args:
        gene_name: Gene name (e.g., 'psbA', 'rbcL', 'trnH')
        feature_type: Feature type (e.g., 'CDS', 'tRNA', 'rRNA')
    
    Returns:
        Hex color string from cpvis default style palette
    """
    gene_lower = gene_name.lower()
    
    # Handle RNA types explicitly
    if feature_type in ("tRNA", "trna"):
        return CPVIS_PALETTE["transfer_rna"]
    if feature_type in ("rRNA", "rrna"):
        return CPVIS_PALETTE["ribosomal_rna"]
    
    # Check gene name prefixes for category mapping
    for prefix, category in CATEGORY_MAPPING.items():
        if gene_lower.startswith(prefix):
            return CPVIS_PALETTE[category]
    
    # Hypothetical/conserved proteins
    if "hypothetical" in gene_lower or "conserved" in gene_lower or "orf" in gene_lower:
        return CPVIS_PALETTE["hypothetical"]
    
    # Default for unmapped CDS
    return CPVIS_PALETTE["other_proteins"]


def get_legend_order():
    """
    Return the canonical order for legend items in cpvis default style.
    
    Returns:
        List of (category_name, display_label, color) tuples
    """
    return [
        ("photosystem_i", "Photosystem I", CPVIS_PALETTE["photosystem_i"]),
        ("photosystem_ii", "Photosystem II", CPVIS_PALETTE["photosystem_ii"]),
        ("cytochrome", "Cytochrome b/f", CPVIS_PALETTE["cytochrome"]),
        ("atp_synthase", "ATP synthase", CPVIS_PALETTE["atp_synthase"]),
        ("rubisco", "RubisCO large subunit", CPVIS_PALETTE["rubisco"]),
        ("nadh_dehydrogenase", "NADH dehydrogenase", CPVIS_PALETTE["nadh_dehydrogenase"]),
        ("rna_polymerase", "RNA polymerase", CPVIS_PALETTE["rna_polymerase"]),
        ("ribosomal_ssu", "Ribosomal proteins (SSU)", CPVIS_PALETTE["ribosomal_ssu"]),
        ("ribosomal_lsu", "Ribosomal proteins (LSU)", CPVIS_PALETTE["ribosomal_lsu"]),
        ("clpp", "ClpP protease", CPVIS_PALETTE["clpp"]),
        ("other_proteins", "Other proteins", CPVIS_PALETTE["other_proteins"]),
        ("hypothetical", "Hypothetical proteins", CPVIS_PALETTE["hypothetical"]),
        ("ribosomal_rna", "Ribosomal RNAs", CPVIS_PALETTE["ribosomal_rna"]),
        ("transfer_rna", "Transfer RNAs", CPVIS_PALETTE["transfer_rna"]),
    ]
