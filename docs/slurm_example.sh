#!/bin/bash
#SBATCH --job-name=cpvis_batch
#SBATCH --output=logs/%j.out
#SBATCH --error=logs/%j.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --time=02:00:00
#SBATCH --mem=32G

# =============================================================================
# cpvis Batch Processing SLURM Script
# 
# Usage: 
#   sbatch slurm_example.sh
# 
# Adjust --cpus-per-task to match the --jobs argument.
# =============================================================================

# 1. Activate Environment
module load python/3.10  # Adjust as needed for your cluster
source /path/to/your/venv/bin/activate

# 2. Configure Paths
INPUT_DIR="data/genomes"      # Directory containing .gbk files
OUTPUT_DIR="results/cpvis_out"
ACCESSION_LIST="accessions.txt" # Optional input list

# 3. Run cpvis
# Option A: Process a directory recursively
echo "Starting batch processing from directory: $INPUT_DIR"
cpvis render "$INPUT_DIR" \
    --out "$OUTPUT_DIR" \
    --recursive \
    --jobs $SLURM_CPUS_PER_TASK \
    --timeout 120 \
    --ir auto \
    --force

# Option B: Process from accession list
# echo "Starting batch processing from list: $ACCESSION_LIST"
# cpvis render "$ACCESSION_LIST" \
#     --out "$OUTPUT_DIR" \
#     --jobs $SLURM_CPUS_PER_TASK \
#     --timeout 120

echo "Done. Results in $OUTPUT_DIR"
