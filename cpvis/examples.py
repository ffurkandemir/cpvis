"""
Example genome fetcher using NCBI Entrez.

Downloads reference chloroplast genomes for testing and demonstration.
"""

import logging
from dataclasses import dataclass
from pathlib import Path
from typing import Optional

logger = logging.getLogger(__name__)


@dataclass
class ExampleGenome:
    """Metadata for an example genome."""
    key: str
    accession: str
    organism: str
    description: str
    category: str  # canonical, ir_lacking, scrambled, reduced, bryophyte


# Curated example genomes covering diverse plastome types
EXAMPLE_GENOMES = {
    # Canonical quadripartite angiosperms
    "arabidopsis": ExampleGenome(
        key="arabidopsis",
        accession="NC_000932.1",
        organism="Arabidopsis thaliana",
        description="Model plant, canonical quadripartite structure",
        category="canonical",
    ),
    "tobacco": ExampleGenome(
        key="tobacco",
        accession="NC_001879.2",
        organism="Nicotiana tabacum",
        description="Tobacco, well-annotated reference",
        category="canonical",
    ),
    "rice": ExampleGenome(
        key="rice",
        accession="NC_001320.1",
        organism="Oryza sativa Japonica Group",
        description="Monocot reference",
        category="canonical",
    ),
    
    # IR-lacking genomes
    "chickpea": ExampleGenome(
        key="chickpea",
        accession="NC_011163.1",
        organism="Cicer arietinum",
        description="Legume with IR loss (IRLC clade)",
        category="ir_lacking",
    ),
    "vicia": ExampleGenome(
        key="vicia",
        accession="MT362055.1",
        organism="Vicia bungei",
        description="Explicitly documented IR-lacking",
        category="ir_lacking",
    ),
    
    # Scrambled/rearranged
    "chlamydomonas": ExampleGenome(
        key="chlamydomonas",
        accession="NC_005353.1",
        organism="Chlamydomonas reinhardtii",
        description="Green alga with highly rearranged gene order",
        category="scrambled",
    ),
    
    # Reduced parasitic
    "epifagus": ExampleGenome(
        key="epifagus",
        accession="M81884.1",
        organism="Epifagus virginiana",
        description="Parasitic plant with reduced plastome (~70kb)",
        category="reduced",
    ),
    
    # Bryophyte
    "marchantia": ExampleGenome(
        key="marchantia",
        accession="NC_037507.1",
        organism="Marchantia polymorpha",
        description="Liverwort reference genome",
        category="bryophyte",
    ),
}


def list_examples() -> list[dict]:
    """
    List available example genomes.
    
    Returns:
        List of genome metadata dicts
    """
    return [
        {
            "key": eg.key,
            "accession": eg.accession,
            "organism": eg.organism,
            "description": eg.description,
            "category": eg.category,
        }
        for eg in EXAMPLE_GENOMES.values()
    ]


def fetch_genome(
    key_or_accession: str,
    output_dir: Optional[Path] = None,
    email: str = "ffurkandemir0@gmail.com",
) -> Path:
    """
    Fetch a genome from NCBI by key or accession.
    
    Args:
        key_or_accession: Either a key from EXAMPLE_GENOMES or an NCBI accession
        output_dir: Directory to save the file (default: current directory)
        email: Email for NCBI Entrez (required by NCBI)
        
    Returns:
        Path to downloaded GenBank file
    """
    try:
        from Bio import Entrez
    except ImportError:
        raise ImportError("Biopython required for genome fetching. Install: pip install biopython")
    
    # Resolve key to accession
    if key_or_accession.lower() in EXAMPLE_GENOMES:
        accession = EXAMPLE_GENOMES[key_or_accession.lower()].accession
        organism = EXAMPLE_GENOMES[key_or_accession.lower()].organism
    else:
        accession = key_or_accession
        organism = "unknown"
    
    output_dir = output_dir or Path.cwd()
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    
    output_file = output_dir / f"{accession.replace('.', '_')}.gbk"
    
    if output_file.exists():
        logger.info(f"File already exists: {output_file}")
        return output_file
    
    logger.info(f"Fetching {accession} ({organism}) from NCBI...")
    
    Entrez.email = email
    
    try:
        handle = Entrez.efetch(
            db="nucleotide",
            id=accession,
            rettype="gb",
            retmode="text",
        )
        content = handle.read()
        handle.close()
        
        output_file.write_text(content)
        logger.info(f"Saved to: {output_file}")
        
        return output_file
        
    except Exception as e:
        raise RuntimeError(f"Failed to fetch {accession}: {e}")


def fetch_all_examples(
    output_dir: Optional[Path] = None,
    email: str = "ffurkandemir0@gmail.com",
) -> list[Path]:
    """
    Fetch all example genomes.
    
    Args:
        output_dir: Directory to save files
        email: Email for NCBI Entrez
        
    Returns:
        List of paths to downloaded files
    """
    output_dir = output_dir or Path.cwd() / "examples" / "genomes"
    paths = []
    
    for key in EXAMPLE_GENOMES:
        try:
            path = fetch_genome(key, output_dir, email)
            paths.append(path)
        except Exception as e:
            logger.error(f"Failed to fetch {key}: {e}")
    
    return paths
