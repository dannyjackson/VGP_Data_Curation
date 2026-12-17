#!/usr/bin/env bash
#SBATCH --job-name=vgp_download
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:15:00
#SBATCH --output=slurm_logs/vgp_download_%A_%a.out
#SBATCH --error=slurm_logs/vgp_download_%A_%a.err

# Usage:
#   LIST=$CURRENT_SNAPSHOT/to_download.csv     # or species_latest_accessions.csv for everything
#   N=$(( $(wc -l < "$LIST") - 1 ))
#   for (( OFFSET=0; OFFSET<N; OFFSET+=1000 )); do
#     SIZE=$(( N - OFFSET < 1000 ? N - OFFSET : 1000 ))
#     sbatch --array=1-"$SIZE"%25 --export=ALL,ACCESSION_LIST="$LIST",OFFSET="$OFFSET" download_vgp_array.sh
#   done

set -euo pipefail

# ---- required array guard ----
if [[ -z "${SLURM_ARRAY_TASK_ID:-}" ]]; then
  echo "ERROR: This script must be submitted as a SLURM array."
  echo "Example:"
  echo '  N=$(( $(wc -l < "$LIST") - 1 ))'
  echo '  sbatch --array=1-"$N"%25 --export=ALL,ACCESSION_LIST="$LIST" download_vgp_array.sh'
  exit 1
fi

# ---- env setup ----
source "${SCRIPTDIR:-/data/VGP_Phase1_v2/scripts/VGP_Data_Curation}/0_Curate_Dataset/config.sh"
source myconda
conda activate ncbi_datasets

ACCESSION_LIST="${ACCESSION_LIST:-${CURRENT_SNAPSHOT}/to_download.csv}"

mkdir -p "$GENOME_DIR"
mkdir -p "$GENOME_DIR/slurm_logs"

# ---- fetch the (headerless) line corresponding to this array index ----
# array task 1 => CSV line 2 (skip header). OFFSET shifts the window so lists longer
# than the cluster's max array size (biowulf: 1000) can be split into chunks.
OFFSET="${OFFSET:-0}"
LINE_NUM=$((SLURM_ARRAY_TASK_ID + OFFSET + 1))
LINE="$(sed -n "${LINE_NUM}p" "$ACCESSION_LIST" || true)"

if [[ -z "${LINE}" ]]; then
  echo "ERROR: No line found for SLURM_ARRAY_TASK_ID=${SLURM_ARRAY_TASK_ID} (expected line ${LINE_NUM})."
  exit 1
fi

# ---- parse CSV line (expects: Species,Accession_GCF,Accession_GCA) ----
IFS=, read -r SPECIES_NAME ACC_GCF ACC_GCA _REST <<< "$LINE"

# trim possible CR (Windows newlines)
SPECIES_NAME="${SPECIES_NAME//$'\r'/}"
ACC_GCF="${ACC_GCF//$'\r'/}"
ACC_GCA="${ACC_GCA//$'\r'/}"

if [[ -z "${SPECIES_NAME}" ]]; then
  echo "ERROR: Empty species name on line ${LINE_NUM}"
  exit 1
fi

# ---- pick accession: prefer GCF; else GCA; else error ----
# (vgp_snapshot.py leaves the GCF column blank when the GCA should be used)
ACCESSION=""
if [[ -n "${ACC_GCF}" ]]; then
  ACCESSION="${ACC_GCF}"
elif [[ -n "${ACC_GCA}" ]]; then
  ACCESSION="${ACC_GCA}"
else
  echo "WARN: ${SPECIES_NAME} has no GCF or GCA; skipping."
  exit 0
fi

OUTDIR="${GENOME_DIR}/${SPECIES_NAME}"
mkdir -p "$OUTDIR"

ZIPFILE="${OUTDIR}/${ACCESSION}.zip"

echo "=== Task ${SLURM_ARRAY_TASK_ID} (+${OFFSET}): ${SPECIES_NAME} -> ${ACCESSION}"
echo "Downloading: ${FILES_TO_DOWNLOAD}"
datasets download genome accession "${ACCESSION}" \
  --include "${FILES_TO_DOWNLOAD}" \
  --filename "${ZIPFILE}"

# Each accession unzips to ${OUTDIR}/ncbi_dataset/data/${ACCESSION}/, so earlier
# versions stay on disk next to the new one. make_reference_lists.sh points at
# whichever accession the current snapshot selected.
echo "Unzipping to: ${OUTDIR}"
unzip -o -q "${ZIPFILE}" -d "${OUTDIR}"
rm -f "${ZIPFILE}"

echo "Done: ${SPECIES_NAME}"
