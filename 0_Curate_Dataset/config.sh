# Shared paths for the VGP Phase 1.2 curation scripts. Sourced by the other scripts.
BASE_DIR="/data/VGP_Phase1_v2"
SCRIPT_DIR="${SCRIPTDIR:-${BASE_DIR}/scripts/VGP_Data_Curation}/0_Curate_Dataset"
GENOME_DIR="${BASE_DIR}/data/genomes"
REF_DIR="${BASE_DIR}/reference_lists"
SNAPSHOT_DIR="${REF_DIR}/snapshots"
SYMLINK_DIR="${BASE_DIR}/data/symlinks"
FILES_TO_DOWNLOAD="gff3,rna,cds,protein,genome,seq-report"

# most recent dated snapshot (YYYY-MM-DD), or empty if none yet
CURRENT_SNAPSHOT="$(ls -d "${SNAPSHOT_DIR}"/20??-??-?? 2>/dev/null | sort | tail -n 1 || true)"
