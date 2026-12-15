#!/bin/bash
#SBATCH --job-name=Xen_MetaAudit
#SBATCH --partition=short
#SBATCH --time=02:00:00
#SBATCH --mem=128G
#SBATCH --cpus-per-task=1
#SBATCH --account=acflint
#SBATCH --qos=normal
#SBATCH --constraint=intel
#SBATCH --output=logs/Xen_MetaAudit_%j.out
#SBATCH --error=logs/Xen_MetaAudit_%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=acflint@uab.edu

set -euo pipefail

cd /home/acflint/R/Projects/XeniumFCProject

module load R/4.4.1-foss-2023b

Rscript --max-ppsize=500000 \
  scripts/xenium_audit_merged_subcluster_metadata.R
