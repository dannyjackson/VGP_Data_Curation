#!/usr/bin/env bash
# Builds the reference lists and the Genespace symlink tree from the CURRENT snapshot's selections.
# Replaces the find-based blocks in the Phase 1.1 walkthrough: because each species folder can now hold
# several accession versions, files are taken only from the accession the snapshot selected.
#
# Outputs (in $REF_DIR):
#   genome_file_summary.csv           Species,Accession,fna,gff,faa,cds  (Y/N)
#   fna_file_list.tsv  gff_file_list.tsv  faa_file_list.tsv  cds_file_list.tsv   Species<TAB>Accession<TAB>path
#   species_requiring_lifted_gff.txt  species with a genome but no NCBI gff
# and refreshes $SYMLINK_DIR/<Species>/<Species>.{fna,gff,faa,cds}
set -euo pipefail
source "${SCRIPTDIR:-/data/VGP_Phase1_v2/scripts/VGP_Data_Curation}/0_Curate_Dataset/config.sh"

LIST="${1:-${CURRENT_SNAPSHOT}/species_latest_accessions.csv}"
mkdir -p "$REF_DIR" "$SYMLINK_DIR"

SUMMARY="${REF_DIR}/genome_file_summary.csv"
echo "Species,Accession,fna,gff,faa,cds" > "$SUMMARY"
for t in fna gff faa cds; do
  echo -e "Species\tAccession\t${t^^}" > "${REF_DIR}/${t}_file_list.tsv"
done

tail -n +2 "$LIST" | while IFS=, read -r SPECIES ACC_GCF ACC_GCA _; do
  SPECIES="${SPECIES//$'\r'/}"; ACC_GCA="${ACC_GCA//$'\r'/}"
  ACC="${ACC_GCF:-$ACC_GCA}"
  [[ -z "$ACC" ]] && continue
  d="${GENOME_DIR}/${SPECIES}/ncbi_dataset/data/${ACC}"

  fna="$(ls "$d"/${ACC}_*_genomic.fna 2>/dev/null | head -n 1 || true)"
  declare -A f=(
    [fna]="$fna"
    [gff]="$( [[ -f "$d/genomic.gff" ]] && echo "$d/genomic.gff" || true)"
    [faa]="$( [[ -f "$d/protein.faa" ]] && echo "$d/protein.faa" || true)"
    [cds]="$( [[ -f "$d/cds_from_genomic.fna" ]] && echo "$d/cds_from_genomic.fna" || true)"
  )

  row="${SPECIES},${ACC}"
  for t in fna gff faa cds; do
    if [[ -n "${f[$t]}" ]]; then
      row+=",Y"
      p="$(readlink -f "${f[$t]}")"
      echo -e "${SPECIES}\t${ACC}\t${p}" >> "${REF_DIR}/${t}_file_list.tsv"
      mkdir -p "${SYMLINK_DIR}/${SPECIES}"
      ln -sfn "$p" "${SYMLINK_DIR}/${SPECIES}/${SPECIES}.${t}"
    else
      row+=",N"
      # drop a stale link left over from an older accession
      rm -f "${SYMLINK_DIR}/${SPECIES}/${SPECIES}.${t}"
    fi
  done
  echo "$row" >> "$SUMMARY"
  unset f
done

awk -F',' 'NR>1 && $3=="Y" && $4=="N" {print $1}' "$SUMMARY" > "${REF_DIR}/species_requiring_lifted_gff.txt"

echo "Wrote $SUMMARY"
echo "  genomes missing (fna=N):   $(awk -F, 'NR>1 && $3=="N"' "$SUMMARY" | wc -l)"
echo "  need lifted gff (gff=N):   $(wc -l < "${REF_DIR}/species_requiring_lifted_gff.txt")"
