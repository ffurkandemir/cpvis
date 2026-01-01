#!/usr/bin/env python3
"""
cpvis 100 Genomes Benchmark & Regression Test Suite
---------------------------------------------------
This script automates the testing of cpvis against 100 diverse chloroplast genomes.
It handles downloading (with fallback for bad data), running cpvis in all modes,
analyzing outputs (SVG/TSV), and generating a comprehensive Markdown summary.

Usage:
    python3 scripts/bench_100_genomes.py
"""

import os
import sys
import time
import json
import csv
import logging
import hashlib
import argparse
import subprocess
import shutil
import math
import xml.etree.ElementTree as ET
from pathlib import Path
from datetime import datetime
from typing import Optional, Dict, List, Tuple
from collections import defaultdict

# Typer/Rich handling if available, else standard
try:
    from rich.console import Console
    from rich.progress import track
    console = Console()
    print_info = lambda x: console.print(f"[bold blue]INFO:[/] {x}")
    print_warn = lambda x: console.print(f"[bold yellow]WARN:[/] {x}")
    print_err = lambda x: console.print(f"[bold red]ERROR:[/] {x}")
    print_success = lambda x: console.print(f"[bold green]SUCCESS:[/] {x}")
except ImportError:
    print_info = lambda x: print(f"INFO: {x}")
    print_warn = lambda x: print(f"WARN: {x}")
    print_err = lambda x: print(f"ERROR: {x}")
    print_success = lambda x: print(f"SUCCESS: {x}")

# BioPython for Entrez
try:
    from Bio import Entrez
    Entrez.email = "ffurkandemir0@gmail.com"  # Please set this or ENV
except ImportError:
    print_err("Biopython is required. Install with: pip install biopython")
    sys.exit(1)

# =============================================================================
# CONFIGURATION
# =============================================================================

OUTPUT_DIR = Path("outputs")
GENOMES_DIR = OUTPUT_DIR / "genomes"
SVGS_DIR = OUTPUT_DIR / "svgs"
REPORTS_DIR = OUTPUT_DIR / "reports"
LOGS_DIR = OUTPUT_DIR / "logs"
MANIFEST_FILE = OUTPUT_DIR / "manifests" / "download_manifest.tsv"

# Ensure dirs exist
for d in [GENOMES_DIR, SVGS_DIR, REPORTS_DIR, LOGS_DIR, MANIFEST_FILE.parent]:
    d.mkdir(parents=True, exist_ok=True)

# Logging setup
logging.basicConfig(
    filename=LOGS_DIR / "bench_100.log",
    level=logging.INFO,
    format="%(asctime)s - %(levelname)s - %(message)s"
)

# 100 Genomes Dataset
DATASET = """001,Arabidopsis thaliana,NC_000932
002,Oryza sativa,NC_001320
003,Zea mays,NC_001666
004,Triticum aestivum,NC_002762
005,Solanum lycopersicum,NC_007898
006,Nicotiana tabacum,NC_001879
007,Glycine max,NC_007942
008,Medicago truncatula,NC_003119
009,Cicer arietinum,NC_011163
010,Pisum sativum,NC_014057
011,Phaseolus vulgaris,NC_009259
012,Helianthus annuus,NC_007977
013,Lactuca sativa,NC_007578
014,Brassica rapa,NC_040849
015,Brassica napus,NC_016734
016,Gossypium hirsutum,NC_007944
017,Populus trichocarpa,NC_009143
018,Vitis vinifera,NC_007957
019,Citrus sinensis,NC_008334
020,Malus domestica,NC_018554
021,Pyrus pyrifolia,NC_015996
022,Prunus persica,NC_014697
023,Fragaria vesca,NC_015206
024,Cucumis sativus,NC_007144
025,Cucumis melo,NC_015983
026,Citrullus lanatus,NC_032008
027,Capsicum annuum,NC_018552
028,Solanum tuberosum,NC_008096
029,Solanum melongena,NC_035239
030,Ipomoea batatas,NC_026703
031,Coffea arabica,NC_008535
032,Coffea canephora,NC_030053
033,Camellia sinensis,NC_020019
034,Rosa chinensis,NC_037492
035,Eucalyptus grandis,NC_014570
036,Acacia ligulata,NC_034822
037,Pinus taeda,NC_021440
038,Picea abies,NC_021456
039,Ginkgo biloba,NC_016986
040,Cycas taitungensis,NC_009618
041,Amborella trichopoda,NC_005086
042,Nymphaea alba,NC_006050
043,Liriodendron tulipifera,NC_008326
044,Ocimum basilicum,NC_035872
045,Mentha spicata,NC_010160
046,Salvia miltiorrhiza,NC_020431
047,Lavandula angustifolia,NC_029370
048,Cannabis sativa,NC_027223
049,Humulus lupulus,NC_028032
050,Papaver somniferum,NC_029434
051,Opuntia ficus-indica,NC_030861
052,Aloe vera,NC_035172
053,Lilium longiflorum,NC_028004
054,Allium cepa,NC_024813
055,Allium sativum,NC_036572
056,Musa acuminata,NC_0222xx*
057,Ananas comosus,NC_016720
058,Asparagus officinalis,NC_034777
059,Orchidaceae sp.,NC_029710
060,Phalaenopsis aphrodite,NC_007499
061,Dendrobium officinale,NC_024019
062,Vanilla planifolia,NC_030729
063,Phoenix dactylifera,NC_013991
064,Cocos nucifera,NC_031696
065,Bambusa oldhamii,NC_024732
066,Sorghum bicolor,NC_008602
067,Hordeum vulgare,NC_008590
068,Secale cereale,NC_024259
069,Avena sativa,NC_027468
070,Saccharum officinarum,NC_006084
071,Eragrostis tef,NC_014217
072,Chenopodium quinoa,NC_034998
073,Spinacia oleracea,NC_002202
074,Beta vulgaris,NC_002511
075,Amaranthus hypochondriacus,NC_022428
076,Daucus carota,NC_008325
077,Petroselinum crispum,NC_008348
078,Apium graveolens,NC_041547
079,Panax ginseng,NC_006290
080,Artemisia annua,NC_020607
081,Echinacea purpurea,NC_021142
082,Valeriana officinalis,NC_018155
083,Rhodiola rosea,NC_034976
084,Fagopyrum esculentum,NC_010776
085,Manihot esculenta,NC_01659605
086,Hevea brasiliensis,NC_015308
087,Ricinus communis,NC_016736
088,Jatropha curcas,NC_012224
089,Theobroma cacao,NC_014676
090,Quercus robur,NC_020152
091,Castanea mollissima,NC_014674
092,Olea europaea,NC_013707
093,Sesamum indicum,NC_016433
094,Linus usitatissimum,NC_016730
095,Dioscorea rotundata,NC_034962
096,Nelumbo nucifera,NC_015605
097,Ostreococcus tauri,NC_008289
098,Volvox carteri,NC_015151
099,Lemna minor,NC_010109
100,Spirodela polyrhiza,NC_015891
"""

# =============================================================================
# HELPER CLASSES
# =============================================================================

class SvgAnalyzer:
    """Simple SVG XML analyzer for metrics and collisions."""
    
    def __init__(self, svg_path):
        self.path = svg_path
        self.ns = {'svg': 'http://www.w3.org/2000/svg'}
        self.tree = None
        self.elements = []
        try:
            self.tree = ET.parse(svg_path)
            self.root = self.tree.getroot()
        except Exception:
            self.root = None

    def get_stats(self):
        if not self.root:
            return {"size_kb": 0, "texts": 0, "paths": 0, "collisions": 0}
            
        size_kb = os.path.getsize(self.path) / 1024
        texts = self.root.findall(".//svg:text", self.ns)
        paths = self.root.findall(".//svg:path", self.ns)
        
        # Heuristic collision detection
        collisions = 0
        coords = []
        for t in texts:
            x = t.get('x')
            y = t.get('y')
            if x and y:
                try:
                    coords.append((float(x), float(y), t.text))
                except ValueError:
                    pass
        
        # Simple N^2 check (canvas is small enough, N usually < 200)
        threshold = 8.0 # pixels
        for i in range(len(coords)):
            for j in range(i + 1, len(coords)):
                d = math.sqrt((coords[i][0]-coords[j][0])**2 + (coords[i][1]-coords[j][1])**2)
                if d < threshold:
                    collisions += 1
        
        return {
            "size_kb": f"{size_kb:.1f}",
            "texts": len(texts),
            "paths": len(paths),
            "collisions": collisions
        }

# =============================================================================
# CORE FUNCTIONS
# =============================================================================

def parse_dataset():
    """Parse the CSV-like dataset string."""
    entries = []
    for line in DATASET.strip().split('\n'):
        parts = line.split(',')
        if len(parts) >= 3:
            entries.append({
                "id": parts[0].strip(),
                "organism": parts[1].strip(),
                "input_acc": parts[2].strip()
            })
    return entries

def search_ncbi(query: str) -> Optional[str]:
    """Search NCBI for a query and return the best Accession."""
    try:
        handle = Entrez.esearch(db="nucleotide", term=query, retmax=1)
        record = Entrez.read(handle)
        handle.close()
        if record["IdList"]:
            # Fetch summary to get accession
            uid = record["IdList"][0]
            handle = Entrez.esummary(db="nucleotide", id=uid)
            summary = Entrez.read(handle)
            handle.close()
            return summary[0]["Caption"] # Usually the Accession
    except Exception as e:
        logging.error(f"Search failed for {query}: {e}")
        return None
    return None

def fetch_genome(entry: Dict) -> Dict:
    """Download the genome, handling resolution logic with robust fallback."""
    input_acc = entry["input_acc"]
    organism = entry["organism"]
    
    # Needs resolution?
    needs_search = False
    if "*" in input_acc or "xx" in input_acc.lower():
        needs_search = True
    
    resolved_acc = input_acc
    method = "direct"
    note = "ok"
    download_url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nucleotide&id={input_acc}&rettype=gbwithparts&retmode=text"

    # Check cache first (for input_acc which effectively acts as resolved_acc initially)
    final_file = GENOMES_DIR / f"{resolved_acc}.gbk"
    if final_file.exists():
        size = final_file.stat().st_size
        sha256 = hashlib.sha256(final_file.read_bytes()).hexdigest()
        return {
            "success": True, "method": "cache", "note": "From cache",
            "resolved_acc": resolved_acc, "path": final_file,
            "sha256": sha256, "file_size": size, "download_url": "cache"
        }

    # Helper to perform search
    def perform_search():
        print_info(f"Searching NCBI for: {organism} chloroplast complete genome")
        query = f"{organism}[Organism] AND chloroplast[Title] AND complete genome[Title]"
        found = search_ncbi(query)
        return found

    # Logic flow
    try:
        if needs_search:
            found = perform_search()
            if found:
                resolved_acc = found
                method = "search_organism"
                note = f"Resolved {input_acc} to {resolved_acc}"
            else:
                return {"success": False, "method": "failed", "note": "Could not resolve accession via search", "resolved_acc": input_acc}

        # Attempt download
        print_info(f"Downloading {resolved_acc}...")
        try:
            handle = Entrez.efetch(db="nucleotide", id=resolved_acc, rettype="gbwithparts", retmode="text")
            data = handle.read()
            handle.close()
        except Exception as e:
            # If download fails (e.g. 400 Bad Request), and we haven't searched yet, try searching now
            if method == "direct" and not needs_search:
                print_warn(f"Direct fetch failed for {resolved_acc} ({e}). Attempting fallback search...")
                found = perform_search()
                if found:
                    resolved_acc = found
                    method = "fallback_search"
                    note = f"Fallback resolved {input_acc} to {resolved_acc}"
                    # Retry download with new accession
                    print_info(f"Downloading resolved {resolved_acc}...")
                    handle = Entrez.efetch(db="nucleotide", id=resolved_acc, rettype="gbwithparts", retmode="text")
                    data = handle.read()
                    handle.close()
                else:
                     raise e # Re-raise if search didn't help
            else:
                raise e # Re-raise if we already gathered this ID via search

        # Validation
        if not data or "LOCUS" not in data:
            raise ValueError("Invalid GenBank data received")

        # Save
        final_file = GENOMES_DIR / f"{resolved_acc}.gbk"
        final_file.write_text(data)
        
        size = len(data)
        sha256 = hashlib.sha256(data.encode('utf-8')).hexdigest()
        
        return {
            "success": True, "method": method, "note": note,
            "resolved_acc": resolved_acc, "path": final_file,
            "sha256": sha256, "file_size": size,
            "download_url": f"https://eutils.ncbi.nlm.nih.gov/...&id={resolved_acc}"
        }

    except Exception as e:
        logging.error(f"Download error {resolved_acc}: {e}")
        return {"success": False, "method": method, "note": str(e), "resolved_acc": resolved_acc}

def run_benchmark():
    entries = parse_dataset()
    results = []
    
    # 1. Download Phase
    print_info(f"Starting download phase for {len(entries)} genomes...")
    for entry in track(entries, description="Downloading..."):
        res = fetch_genome(entry)
        entry.update(res)
        with open(MANIFEST_FILE, "a") as f:
            f.write(f"{datetime.now()}\t{entry['id']}\t{entry['input_acc']}\t{entry.get('resolved_acc')}\t{entry.get('success')}\t{entry.get('method')}\n")
    
    # 2. Execution Phase
    print_info("Starting execution phase (4 modes per genome)...")
    for entry in track(entries, description="Processing..."):
        if not entry.get("success"):
            entry["bench_results"] = {}
            results.append(entry)
            continue
            
        genome_path = entry["path"]
        genome_id = entry["resolved_acc"]
        entry["bench_results"] = {}
        
        modes = ["annotation", "detect", "auto", "off"]
        
        for mode in modes:
            out_base = SVGS_DIR / genome_id / mode
            out_base.parent.mkdir(parents=True, exist_ok=True)
            svg_path = out_base.with_suffix(".svg")
            report_path = Path(f"{out_base}_report.tsv")
            dump_path = Path(f"{out_base}_candidates.json")
            
            cmd = [
                "cpvis", "render", str(genome_path),
                "--out", str(svg_path),
                "--ir", mode,
                "--report", str(report_path),
                "--size", "800"
            ]
            
            # Dump candidates if detect or auto (for debug)
            if mode in ["detect"]:
                cmd.extend(["--dump-ir-candidates", str(dump_path)])
                
            try:
                # Run cpvis
                t0 = time.time()
                try:
                    proc = subprocess.run(cmd, capture_output=True, text=True, timeout=15)
                    duration = time.time() - t0
                except subprocess.TimeoutExpired:
                     logging.error(f"Timeout {genome_id} mode {mode}")
                     entry["bench_results"][mode] = {"error": "Timeout", "duration": f"{time.time()-t0:.2f}s"}
                     continue
                
                duration = time.time() - t0
                
                # Parse Results
                run_data = {
                    "duration": f"{duration:.2f}s",
                    "exit_code": proc.returncode,
                    "svg_path": str(svg_path) if svg_path.exists() else None,
                    "report_path": str(report_path) if report_path.exists() else None,
                    "candidates_path": str(dump_path) if dump_path.exists() else None,
                    "stdout": proc.stdout,
                    "stderr": proc.stderr
                }
                
                # Parse TSV Report
                if report_path.exists():
                    report_content = {}
                    for line in report_path.read_text().splitlines():
                        if "\t" in line and not line.startswith("#"):
                            k, v = line.split("\t", 1)
                            report_content[k.strip()] = v.strip()
                    run_data["report"] = report_content
                else:
                    run_data["report"] = {}
                    
                # Analyze SVG
                analyzer = SvgAnalyzer(svg_path)
                run_data["svg_stats"] = analyzer.get_stats()
                
                entry["bench_results"][mode] = run_data
                
            except Exception as e:
                logging.error(f"Run error {genome_id} mode {mode}: {e}")
                entry["bench_results"][mode] = {"error": str(e)}

        results.append(entry)

    # 3. Report Generation Phase
    generate_markdown_report(results)

def generate_markdown_report(results):
    print_info("Generating full report...")
    report_file = REPORTS_DIR / "cpvis_100_genomes_full_report.md"
    
    with open(report_file, "w") as f:
        # A) Header
        f.write("# cpvis 100 Genomes Benchmark Report\n\n")
        f.write(f"**Date:** {datetime.now()}\n")
        f.write(f"**Total Inputs:** {len(results)}\n")
        
        # B) Summary Statistics
        success_count = sum(1 for r in results if r.get("success"))
        f.write(f"**Resolved/Downloaded:** {success_count}/{len(results)}\n\n")
        
        # Unresolved list
        unresolved = [r for r in results if not r.get("success")]
        if unresolved:
            f.write("## Unresolved Inputs\n")
            for r in unresolved:
                f.write(f"- ID: {r['id']} ({r['organism']}) - {r['input_acc']} -> Error: {r.get('note')}\n")
            f.write("\n")
            
        # C) Summary Table
        f.write("## Results Summary\n\n")
        f.write("| ID | Organism | Accession | Auto Status | IR Len | Method | Collisions | Time |\n")
        f.write("|---|---|---|---|---|---|---|---|\n")
        
        for r in results:
            if not r.get("success"):
                f.write(f"| {r['id']} | {r['organism']} | {r['input_acc']} | FAILED | - | - | - | - |\n")
                continue
                
            auto_res = r["bench_results"].get("auto", {})
            report = auto_res.get("report", {})
            svg_stats = auto_res.get("svg_stats", {"collisions": "-"})
            
            status = report.get("status", "err")
            method = report.get("detection_method", "-")
            
            # IR length logic
            ira_len = report.get("IRa_length", "NA")
            if ira_len == "NA" and "candidates_found" in report: # Try to get best len debug
                ira_len = report.get("best_candidate_len", "NA")
                
            f.write(f"| {r['id']} | {r['organism']} | {r['resolved_acc']} | {status} | {ira_len} | {method} | {svg_stats['collisions']} | {auto_res.get('duration')} |\n")

        # D) Edge Case Gallery (Subset)
        f.write("\n## Edge Case Highlights\n")
        
        def find_example(cond_func, name):
            found = next((r for r in results if r.get("success") and cond_func(r["bench_results"]["auto"].get("report", {}))), None)
            if found:
                rep = found["bench_results"]["auto"]["report"]
                f.write(f"### {name}: {found['organism']} ({found['resolved_acc']})\n")
                f.write(f"- Status: {rep.get('status')} ({rep.get('detection_method')})\n")
                f.write(f"- IR Length: {rep.get('IRa_length', 'NA')}\n")
                f.write(f"- Note: {rep.get('note', '')}\n\n")

        find_example(lambda x: x.get("status") == "absent", "IR Absent (Legume)")
        find_example(lambda x: x.get("status") == "detected" and x.get("detection_method") == "de_novo", "De Novo Detected (Fixed)")
        find_example(lambda x: x.get("status") == "annotated", "Reference Annotated")
        
        # E) Detailed Logs
        f.write("\n## Detailed Report per Genome\n")
        
        for r in results:
            if not r.get("success"): continue
            
            f.write(f"\n### {r['id']}: {r['organism']} ({r['resolved_acc']})\n")
            f.write(f"- Input: `{r['input_acc']}` -> Resolved by: `{r.get('method')}`\n")
            
            f.write("<details>\n<summary>Click to view Reports</summary>\n\n")
            
            # Table for modes
            f.write("| Mode | Status | Confidence | IRa Len | Collisions | Error Notes |\n")
            f.write("|---|---|---|---|---|---|\n")
            for mode in ["annotation", "detect", "auto", "off"]:
                res = r["bench_results"].get(mode, {})
                rep = res.get("report", {})
                stats = res.get("svg_stats", {})
                
                # Extract error notes if any
                notes = []
                for k, v in rep.items():
                    if k.startswith("note"):
                        notes.append(v)
                note_str = "<br>".join(notes) if notes else "-"
                
                f.write(f"| {mode} | {rep.get('status')} | {rep.get('confidence')} | {rep.get('IRa_length', 'NA')} | {stats.get('collisions', '-')} | {note_str} |\n")
            
            # Dump candidates info if available (from detect mode)
            detect_res = r["bench_results"].get("detect", {})
            if detect_res and detect_res.get("candidates_path"):
                 cand_path = Path(detect_res["candidates_path"])
                 if cand_path.exists():
                     try:
                         data = json.loads(cand_path.read_text())
                         f.write(f"\n**IR Candidates Debug ({len(data.get('candidates', []))} found):**\n")
                         f.write(f"- Best Len: {data.get('best_candidate_len')}\n")
                         f.write(f"- Decision: {data.get('decision')}\n")
                     except:
                         pass

            f.write("\n</details>\n")
            
    print_success(f"Report generated: {report_file}")

if __name__ == "__main__":
    run_benchmark()
