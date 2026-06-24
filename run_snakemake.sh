#!/bin/bash
# ==============================================================================
# run_snakemake.sh — Execute the full AD-PD pipeline via Snakemake
# Usage: bash run_snakemake.sh [dry|force|dag]
#   (no arg) : run the pipeline (skips already-complete steps)
#   dry       : dry-run — show what would execute without running
#   force     : force re-run ALL steps from scratch
#   dag       : generate DAG visualization (requires graphviz)
# ==============================================================================

set -euo pipefail

SN_DIR="D:/on going/project on the GO/ad-pd/pd-ad 3"
SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"

# Shell check: we need bash on Windows (Git Bash / MSYS2 / WSL)
if ! command -v snakemake &>/dev/null; then
    echo "ERROR: snakemake not found. Install with: pip install snakemake"
    exit 1
fi

if ! command -v Rscript &>/dev/null; then
    echo "WARNING: Rscript not on PATH. Will use:"
    echo "  D:/R.lib/R-4.4.1/bin/Rscript.exe"
fi

# Ensure log directory exists
mkdir -p "$SN_DIR/logs"

cd "$SN_DIR"

case "${1:-run}" in
    dry)
        echo "=== DRY RUN ==="
        snakemake --cores 4 -n --printshellcmds
        ;;
    force)
        echo "=== FORCE ALL (fresh run) ==="
        snakemake --cores 4 --forceall --printshellcmds --keep-going 2>&1 | tee "logs/_pipeline_run_$(date +%Y%m%d_%H%M%S).log"
        ;;
    dag)
        echo "=== Generating DAG ==="
        snakemake --cores 1 --dag | dot -Tpdf > "logs/pipeline_dag.pdf"
        echo "DAG saved to: logs/pipeline_dag.pdf"
        ;;
    run|"")
        echo "=== RUNNING PIPELINE (skip completed steps) ==="
        snakemake --cores 4 --printshellcmds --keep-going 2>&1 | tee "logs/_pipeline_run_$(date +%Y%m%d_%H%M%S).log"
        ;;
    *)
        echo "Usage: bash run_snakemake.sh [dry|force|dag]"
        exit 1
        ;;
esac

echo ""
echo "Done. Results collected in: $SN_DIR/result 6-9/"
