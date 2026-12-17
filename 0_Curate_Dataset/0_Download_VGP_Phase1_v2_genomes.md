# Download the latest genome accessions
*Ported from SexChromosomeVGP/0_Curate_Dataset/0_Download_VGP_phase1_genomes.md — December 17th, 2026*

Set up environment and working directory
```
source myconda
mamba activate ncbi_datasets

PROJDIR=/data/VGP_Phase1_v2/

cd ${PROJDIR}

mkdir reference_lists data analyses scripts
cd scripts
git clone https://github.com/dannyjackson/VGP_Data_Curation

SCRIPTDIR=/data/VGP_Phase1_v2/scripts/VGP_Data_Curation/
```
All other paths live in `${SCRIPTDIR}/0_Curate_Dataset/config.sh`. Export `SCRIPTDIR` so sbatch jobs see it, and confirm `datasets` supports `--assembly-version`:
```
export SCRIPTDIR
chmod +x ${SCRIPTDIR}/0_Curate_Dataset/*.sh
mkdir -p ${PROJDIR}/data/genomes/slurm_logs ${PROJDIR}/reference_lists/snapshots
datasets --version
datasets summary genome accession --help | grep -- --assembly-version   # must exist
```

## Layout
```
/data/VGP_Phase1_v2/
  scripts/VGP_Data_Curation/0_Curate_Dataset/   # these scripts
  data/genomes/<Species>/ncbi_dataset/data/<Accession>/   # one folder per accession version downloaded
  data/symlinks/<Species>/<Species>.{fna,gff,faa,cds}     # for Genespace
  reference_lists/
    snapshots/<YYYY-MM-DD>/   # one per sheet download (see vgp_snapshot.py)
    genome_file_summary.csv, {fna,gff,faa,cds}_file_list.tsv, species_requiring_lifted_gff.txt
  analyses/
```

## 1. Snapshot the sheet and resolve the latest GCF/GCA for every species
Download the Google Sheet as CSV ("VGP Ordinal List - VGP Phase 1+.csv"), copy it to `${PROJDIR}/reference_lists/` on biowulf, rename it to "VGP_Ordinal_List_VGP_Phase_1.2.csv" then:
```
cd ${SCRIPTDIR} && git pull && cd ${PROJDIR}/reference_lists

source ${SCRIPTDIR}/0_Curate_Dataset/config.sh

python ${SCRIPTDIR}/0_Curate_Dataset/vgp_snapshot.py \
  --sheet VGP_Ordinal_List_VGP_Phase_1.2.csv \
  --outdir "$SNAPSHOT_DIR" \
  --overrides ${SCRIPTDIR}/0_Curate_Dataset/overrides.tsv

source ${SCRIPTDIR}/0_Curate_Dataset/config.sh    # refresh CURRENT_SNAPSHOT
ls "$CURRENT_SNAPSHOT"
```
This replaces `make_latest_gca_gcf_csv.sh` **and** the `sed -i` edits to `species_latest_accessions.csv` (those now live in `overrides.tsv`).

### Review before downloading
```
# what changed since last snapshot
column -t -s$'\t' "$CURRENT_SNAPSHOT/changes.tsv" | less -S

# species where a GCA was released after the latest GCF
awk -F'\t' 'NR==1 || $NF ~ /GCA_NEWER_THAN_GCF/' "$CURRENT_SNAPSHOT/genome_versions.tsv" | cut -f1,11- | column -t -s$'\t'

# everything else that needs a human look
awk -F'\t' 'NR>1 && $NF ~ /NOT_FOUND|NOT_CURRENT|DIFFERENT_ASSEMBLY|OTHER_HAP|OVERRIDE_OUTDATED|GCF_LOWER_LEVEL/ {print $1"\t"$NF}' \
  "$CURRENT_SNAPSHOT/genome_versions.tsv"

# species in the sheet that have no GCA yet (SUB / PRJEB / blank) -- expected, not downloaded
awk -F'\t' '$NF ~ /NO_GCA_IN_SHEET/ {print $1"\t"$5}' "$CURRENT_SNAPSHOT/genome_versions.tsv"
```
If a choice needs changing, add a row to `overrides.tsv` (`Species<TAB>Accession|GCA|GCF<TAB>Reason`) and re-run step 1 with the same `--date`; it overwrites that day's snapshot.

## 2. Download new or changed genomes
`to_download.csv` holds only species that are new or whose selected accession changed. On the first run it is every species.
```
LIST="$CURRENT_SNAPSHOT/to_download.csv"
N=$(( $(wc -l < "$LIST") - 1 ))
cd "$GENOME_DIR"
sbatch --array=1-"$N"%25 --export=ALL,ACCESSION_LIST="$LIST" ${SCRIPTDIR}/0_Curate_Dataset/download_vgp_array.sh
```

### Some inevitably fail, due to pinging NCBI too many times. Run the following to catch it up:
```
cd ${SCRIPTDIR}/0_Curate_Dataset
./find_failed_downloads.sh "$CURRENT_SNAPSHOT/to_download.csv"
./download_vgp_list.sh "$REF_DIR/did_not_run.csv"
./find_failed_downloads.sh "$CURRENT_SNAPSHOT/to_download.csv"   # repeat until 0
```

#### Check progress and confirm output
```
cd "$GENOME_DIR"
find . -type f -name '*_genomic.fna' | grep -v 'cds_from_genomic' | wc -l
find . -type f -name '*.gff' | wc -l
find . -type f -name '*.zip' | wc -l
ls -d */ | grep -v slurm_logs | wc -l
```

## 3. Species-specific fixes
### Rename X chromosome in Narcine bancroftii
```
cd ${SCRIPTDIR}/0_Curate_Dataset
./fix_narcine_bancroftii_X.sh
```
Safe to re-run; it exits if there is nothing to rename. Re-run after any update to this species' accession.

## 4. Reference lists and Genespace symlinks
```
./make_reference_lists.sh
grep ',N,' "$REF_DIR/genome_file_summary.csv" | head     # anything missing
cat "$REF_DIR/species_requiring_lifted_gff.txt"
```
Built from the current snapshot's selected accession only, so older versions still on disk are ignored and symlinks move to the new version automatically.

### Split species needing a GFF by lineage
```
python ${SCRIPTDIR}/0_Curate_Dataset/split_gff_by_lineage.py \
  --ref "$CURRENT_SNAPSHOT/sheet.csv" \
  --gff "$REF_DIR/species_requiring_lifted_gff.txt" \
  --outdir "$REF_DIR/gff_by_lineage"
```

## Remove zip files (ideally none should still exist)
```
cd "$GENOME_DIR"
find . -mindepth 2 -maxdepth 2 -type f -name "*.zip"
find . -mindepth 2 -maxdepth 2 -type f -name "*.zip" -delete
```

## Notes carried over from Phase 1.1
- **Panthera onca** (hap swap to `GCA_046562875.2`) and **Anniella stebbinsi** (`GCA_051312515.2`) were manual fixes in 1.1. The Phase 1+ sheet now lists these accessions directly, so no override is needed.
- **Pseudacris triseriata** was downloaded by hand in 1.1. It's now in the sheet as `GCA_053478255.2`.
- The **did_not_run** list from 1.1 (Saccopteryx, Artibeus, Hoplias, Hypanus, Lepisosteus, Acridotheres, Zootoca) was a workaround for the old script failing. All of them now resolve from the sheet.
- **Saccopteryx check:** the 1.1 manual list gave *S. bilineata* `GCF_036850995.1` and *S. leptura* `GCF_036850765.1`. The Phase 1+ sheet has them the other way round (*bilineata* `GCA_036850765.2`, *leptura* `GCA_036850995.1`). Confirm which is right in the Phase 1.1 download:
  ```
  grep -h organismName /data/Wilson_Lab/data/VGP_genomes_phase1/genomes/Saccopteryx_*/ncbi_dataset/data/assembly_data_report.jsonl \
    | grep -o '"accession":"[^"]*"\|"organismName":"[^"]*"'
  ```
