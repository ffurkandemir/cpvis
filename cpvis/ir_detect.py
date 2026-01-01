"""
Enhanced IR (Inverted Repeat) detection for chloroplast genomes.
Updates: 
- Strict prioritization of rRNA anchors.
- Uses normalized names from GenBank parser.
"""

import logging
from dataclasses import dataclass, field
from enum import Enum
from typing import Optional, List, Dict
import json
import collections

from .model import Feature, FeatureType, Genome, Region, RegionType

logger = logging.getLogger(__name__)


class AbsentPolicy(Enum):
    """Policy for declaring IR absent."""
    CONSERVATIVE = "conservative"
    STRICT = "strict"


class DetectionMethod(Enum):
    """Method used for IR detection."""
    RRN_ANCHOR = "rrn_anchor"
    KMER_GENERAL = "kmer_general"
    NONE = "none"


@dataclass
class IRCandidate:
    """A candidate IR region."""
    start: int
    end: int
    length: int
    identity: float = 1.0
    method: str = "unknown"
    reason_filtered: Optional[str] = None
    
    def to_dict(self) -> dict:
        return {
            "start": self.start,
            "end": self.end,
            "length": self.length,
            "identity": self.identity,
            "method": self.method,
            "reason_filtered": self.reason_filtered,
        }


@dataclass
class IRDetectionResult:
    """Complete result of IR detection attempt."""
    success: bool
    ira: Optional[Region] = None
    irb: Optional[Region] = None
    
    # Debug info
    method_used: DetectionMethod = DetectionMethod.NONE
    candidates_found: int = 0
    best_candidate_len: Optional[int] = None
    best_candidate_identity: Optional[float] = None
    candidates: list = field(default_factory=list)
    
    # Decision info
    absent_evidence_count: int = 0
    notes: list = field(default_factory=list)
    
    def to_debug_json(self, genome_length: int, params: dict) -> dict:
        return {
            "genome_length": genome_length,
            "method_used": self.method_used.value,
            "params": params,
            "candidates_found": self.candidates_found,
            "candidates": [c.to_dict() for c in self.candidates],
            "notes": self.notes,
            "decision": "detected" if self.success else "not_found",
        }


# ============================================================================
# rRNA Gene Helpers
# ============================================================================

def find_rrn_genes(features: list[Feature]) -> list[Feature]:
    """Find features that start with rrn (normalized)."""
    return [f for f in features if f.feature_type == FeatureType.RRNA or f.name.startswith('rrn')]


def count_rrn_copies(features: list[Feature]) -> dict[str, int]:
    """
    Count copies of rRNA genes by unique positions.
    Assumes normalization (rrn16, rrn23, rrn4.5, rrn5) is done by parser.
    """
    positions = {}
    for f in features:
        if f.feature_type == FeatureType.RRNA or f.name.startswith("rrn"):
            # Use strict canonical names
            name = f.name
            if name not in positions:
                positions[name] = set()
            positions[name].add(f.midpoint)
            
    return {gene: len(pos_set) for gene, pos_set in positions.items()}


# ============================================================================
# Core Helpers
# ============================================================================

def get_circular_subsequence(seq: str, start: int, length: int) -> str:
    genome_len = len(seq)
    parts = []
    # Optimization: slice handling wrap
    end = start + length
    if end <= genome_len:
        return seq[start:end]
    else:
        return seq[start:] + seq[:end % genome_len]


def normalize_position(pos: int, genome_len: int) -> int:
    return pos % genome_len


def reverse_complement(seq: str) -> str:
    complement = str.maketrans("ATGCN", "TACGN")
    return seq.upper().translate(complement)[::-1]


def calculate_identity(seq1: str, seq2: str) -> float:
    if not seq1: return 0.0
    matches = sum(1 for a, b in zip(seq1.upper(), seq2.upper()) if a == b)
    return matches / len(seq1)



def optimize_anchor_alignment(genome, pos1, pos2, window=1000, max_shift=200):
    """
    Find best phase alignment for pos2 (IRb) relative to pos1 (IRa).
    Checks window around pos2+shift to match RC(window around pos1).
    """
    if not genome.sequence: return pos2
    
    seq = genome.sequence.upper()
    genome_len = len(seq)
    
    start1 = normalize_position(pos1 - window//2, genome_len)
    seq1 = get_circular_subsequence(seq, start1, window)
    
    best_shift = 0
    best_ident = -1.0
    
    best_direct_ident = -1.0
    
    # Scan coarse then fine? Or just scan range. 
    # +/- 200bp should cover annotation errors.
    # Step 10bp
    for shift in range(-max_shift, max_shift + 1, 10):
        start2 = normalize_position(pos2 - window//2 + shift, genome_len)
        seq2 = get_circular_subsequence(seq, start2, window)
        
        # Check Inverted
        seq2_rc = reverse_complement(seq2)
        ident = calculate_identity(seq1, seq2_rc)
        
        # Check Direct
        ident_direct = calculate_identity(seq1, seq2)
        if ident_direct > best_direct_ident:
            best_direct_ident = ident_direct
        
        if ident > best_ident:
            best_ident = ident
            best_shift = shift
            
    # Debug
    logger.info(f"Optimization best identity (Inverted): {best_ident:.4f} at shift {best_shift}")
    logger.info(f"Optimization best identity (Direct): {best_direct_ident:.4f}")
    
    return pos2 + best_shift


def detect_ir_rrn_anchor(
    genome: Genome,
    min_ir_len: int = 10000,
    min_identity: float = 0.95,
    rrn_window: int = 30000,
) -> IRDetectionResult:
    """
    Detect IR using rRNA genes as anchors.
    Strict logic: requires 2 copies of canonical rRNA.
    Iterates through priorities (rrn23, rrn16...) until a valid alignment is found.
    Uses Asymmetric Expansion.
    """
    result = IRDetectionResult(success=False, method_used=DetectionMethod.RRN_ANCHOR)
    
    if not genome.sequence:
        result.notes.append("No sequence available")
        return result
    
    rrn_genes = find_rrn_genes(genome.features)
    rrn_copies = count_rrn_copies(genome.features)
    
    result.notes.append(f"Found rRNA genes: {len(rrn_genes)}")
    result.notes.append(f"rRNA copy counts: {rrn_copies}")
    
    if not rrn_genes:
        result.notes.append("No canonical rRNA found")
        return result

    priorities = ['rrn23', 'rrn16', 'rrn4.5', 'rrn5']
    seq = genome.sequence.upper()
    genome_len = len(seq)
    
    # Define expansion helper
    def extend(start1, start2, direction):
        best_ext = 0
        step = 500
        limit = 30000
        for length in range(0, limit, step):
            if length == 0: continue
            if direction == -1: # Left
                s1 = normalize_position(start1 - length, genome_len)
                sub1 = get_circular_subsequence(seq, s1, length)
                s2 = start2 # Right for sec copy
                sub2 = get_circular_subsequence(seq, s2, length)
            else: # Right
                s1 = start1
                sub1 = get_circular_subsequence(seq, s1, length)
                s2 = normalize_position(start2 - length, genome_len) # Left for sec copy
                sub2 = get_circular_subsequence(seq, s2, length)

            if calculate_identity(sub1, reverse_complement(sub2)) < min_identity:
                return length - step
            best_ext = length
        return best_ext

    # Iterate priorities
    for key in priorities:
        if rrn_copies.get(key, 0) < 2:
            continue
            
        anchor_name = key
        result.notes.append(f"Trying anchor candidate: {anchor_name}")
        
        anchor_feats = [f for f in rrn_genes if f.name == anchor_name]
        anchor_feats.sort(key=lambda f: f.start)
        
        if len(anchor_feats) < 2: 
            result.notes.append(f"Skipping {anchor_name}: features < 2")
            continue
            
        pos1 = anchor_feats[0].midpoint
        pos2 = anchor_feats[1].midpoint
        
        # Optimization
        pos2_corrected = optimize_anchor_alignment(genome, pos1, pos2, max_shift=3000)
        
        # Quick Check
        s1 = normalize_position(pos1 - 500, genome_len)
        s2 = normalize_position(pos2_corrected - 500, genome_len)
        sub1 = get_circular_subsequence(seq, s1, 1000)
        sub2 = get_circular_subsequence(seq, s2, 1000)
        ident = calculate_identity(sub1, reverse_complement(sub2))
        
        if ident < 0.8:
            result.notes.append(f"Anchor {anchor_name} poor alignment ({ident:.2f})")
            continue
            
        if pos2_corrected != pos2:
            result.notes.append(f"Aligned {anchor_name} shift: {pos2_corrected - pos2}")
            pos2 = pos2_corrected
            
        # Expansion
        ext_left = extend(pos1, pos2, direction=-1)
        ext_right = extend(pos1, pos2, direction=1)
        total_len = ext_left + ext_right
        
        result.notes.append(f"Expanded {anchor_name}: L={ext_left}, R={ext_right}, Total={total_len}")
        
        if total_len >= min_ir_len:
            result.success = True
            result.best_candidate_len = total_len
            result.best_candidate_identity = 0.99 
            
            ir1_start = normalize_position(pos1 - ext_left, genome_len)
            ir1_end = normalize_position(pos1 + ext_right, genome_len)
            ir2_start = normalize_position(pos2 - ext_right, genome_len)
            ir2_end = normalize_position(pos2 + ext_left, genome_len)
            
            result.ira = Region(RegionType.IRA, ir1_start, ir1_end)
            result.irb = Region(RegionType.IRB, ir2_start, ir2_end)
            result.notes.append(f"Inferred from rRNA anchor: {anchor_name}")
            return result
        else:
             result.notes.append(f"Expansion too short for {anchor_name}")

    result.notes.append("All anchors failed alignment/expansion check")
    return result


# ============================================================================
# IR Detection: K-mer general method
# ============================================================================

def detect_ir_kmer(
    genome: Genome,
    min_ir_len: int = 10000,
    max_ir_len: int = 40000,
    kmer_size: int = 31,
    min_identity: float = 0.95,
) -> IRDetectionResult:
    """
    Detect IR using k-mer seed-and-extend approach.
    Handles circular genomes via modular arithmetic.
    """
    result = IRDetectionResult(success=False, method_used=DetectionMethod.KMER_GENERAL)
    
    if not genome.sequence:
        result.notes.append("No sequence available")
        return result
    
    seq = genome.sequence.upper()
    length = len(seq)
    
    # Create reverse complement
    rev_comp = reverse_complement(seq)
    
    # Build k-mer index for forward sequence
    # Optimization: sparse sampling
    kmer_positions = collections.defaultdict(list)
    step = 50 # Optimization from previous iteration approach logic if needed, but here rigorous index
    # Using 1-step index for accuracy or sparse? 
    # Let's use strict index but check if performance is OK. 100kb is small.
    
    for i in range(length - kmer_size + 1):
        kmer = seq[i:i+kmer_size]
        if 'N' not in kmer:
            kmer_positions[kmer].append(i)
    
    # Find matches in reverse complement
    matches = []
    for i in range(length - kmer_size + 1):
        kmer = rev_comp[i:i+kmer_size] # kmer from RevComp
        if kmer in kmer_positions:
            for fwd_pos in kmer_positions[kmer]:
                # rev_pos relative to Forward start?
                # If rev_comp[i] matches seq[fwd], then seq[L-i-1] roughly matches.
                # Just store raw coords for clustering
                rev_pos = length - i - kmer_size 
                matches.append((fwd_pos, rev_pos))
    
    result.notes.append(f"K-mer matches: {len(matches)}")
    
    if len(matches) < 50:
        result.notes.append("Insufficient k-mer matches")
        result.absent_evidence_count += 1
        return result
    
    # Cluster by diagonal
    diagonals = collections.defaultdict(list)
    for fwd, rev in matches:
        diag = (fwd + rev) // 500
        diagonals[diag].append((fwd, rev))
    
    if not diagonals:
        result.notes.append("No diagonal clusters found")
        return result
        
    sorted_diags = sorted(diagonals.keys(), key=lambda d: len(diagonals[d]), reverse=True)
    best_diag = sorted_diags[0]
    cluster_matches = diagonals[best_diag]
    
    if len(cluster_matches) < 50:
        return result
        
    fwd_positions = sorted(list(set(m[0] for m in cluster_matches)))
    
    groups = []
    if fwd_positions:
        current = [fwd_positions[0]]
        for i in range(1, len(fwd_positions)):
            if fwd_positions[i] - fwd_positions[i-1] > 2000:
                groups.append(current)
                current = []
            current.append(fwd_positions[i])
        groups.append(current)
        
    if len(groups) != 2:
        if len(groups) > 2:
             groups.sort(key=len, reverse=True)
             groups = groups[:2]
        else:
             result.notes.append(f"Found {len(groups)} regions, expected 2")
             return result
             
    g1_start, g1_end = min(groups[0]), max(groups[0]) + kmer_size
    g2_start, g2_end = min(groups[1]), max(groups[1]) + kmer_size
    g1_len = g1_end - g1_start
    g2_len = g2_end - g2_start
    avg_len = (g1_len + g2_len) // 2
    
    if avg_len < min_ir_len:
         result.notes.append(f"Too short ({avg_len})")
         return result
         
    if avg_len > max_ir_len:
         result.notes.append(f"Too long ({avg_len})")
         return result # Or just cap it? User set max.
         
    # Success
    result.success = True
    result.best_candidate_len = avg_len
    
    # Create final regions
    ir1_end_norm = (g1_start + avg_len) % genome.length
    ir2_end_norm = (g2_start + avg_len) % genome.length
    
    result.ira = Region(RegionType.IRA, g1_start, ir1_end_norm)
    result.irb = Region(RegionType.IRB, g2_start, ir2_end_norm)
    
    result.notes.append(f"Detected IR pairs via K-mer: {g1_start}-{ir1_end_norm}")
    return result


def detect_inverted_repeats_enhanced(
    genome: Genome,
    min_ir_len: int = 10000,
    max_ir_len: int = 40000,
    min_identity: float = 0.95,
    kmer_size: int = 31,
    rrn_window: int = 30000,
    absent_policy: AbsentPolicy = AbsentPolicy.CONSERVATIVE,
) -> IRDetectionResult:
    """
    Enhanced IR detection with strict priority:
    1. rRNA Anchor
    2. K-mer Fallback
    """
    # Try Anchor
    result = detect_ir_rrn_anchor(genome, min_ir_len, min_identity, rrn_window)
    
    if result.success:
        return result
        
    # Fallback
    kmer_result = detect_ir_kmer(genome, min_ir_len, max_ir_len, kmer_size, min_identity)
    kmer_result.notes = result.notes + ["Fallback to k-mer method"] + kmer_result.notes
    
    return kmer_result


def should_declare_absent(
    result: IRDetectionResult,
    policy: AbsentPolicy,
    rrn_copy_counts: dict,
) -> bool:
    if policy == AbsentPolicy.STRICT: return True
    
    ev = result.absent_evidence_count
    if result.candidates_found == 0: ev += 1
    
    if rrn_copy_counts:
        if all(c == 1 for c in rrn_copy_counts.values()):
            ev += 1
            
    return ev >= 2
