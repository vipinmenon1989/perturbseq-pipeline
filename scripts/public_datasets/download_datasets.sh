#!/usr/bin/env bash
# Reproducible download of the three independent public validation datasets.
#
#   Norman et al. 2019  Science   10.1126/science.aax4438   GSE133344
#   Yao et al. 2024     Nat Biot  10.1038/s41587-023-01964-9 GSE221321
#   Wessels et al. 2023 Nat Meth  10.1038/s41592-022-01705-x GSE213957
#
# Downloads are resumable (curl -C -). Each file's SHA-256 and byte size are
# written to manifests/<dataset>_checksums.tsv after the transfer.
#
# Usage:  bash scripts/public_datasets/download_datasets.sh [norman|yao|wessels|all] [workspace]
#
# <workspace> defaults to ./genetic_interaction_workspace in the current
# directory. Everything is written under it: raw/, manifests/, logs/. Nothing is
# written into the repository, and no dataset is committed.
set -euo pipefail

ROOT="${2:-$(pwd)/genetic_interaction_workspace}"
RAW="$ROOT/raw"
MAN="$ROOT/manifests"
LOG="$ROOT/logs"
mkdir -p "$RAW" "$MAN" "$LOG"

fetch() {  # fetch <url> <destdir>
  local url="$1" dest="$2" name
  name="$(basename "$url")"
  mkdir -p "$dest"
  echo "[$(date -Is)] GET $url"
  curl -fL --no-progress-meter --retry 5 --retry-delay 10 --retry-connrefused -C - \
       -o "$dest/$name" "$url"
}

manifest() {  # manifest <dataset> <dir>
  local ds="$1"
  local dir="$2"
  local out="$MAN/${ds}_checksums.tsv"
  printf 'file\tbytes\tsha256\tdownloaded_utc\n' > "$out"
  local now; now="$(date -u +%Y-%m-%dT%H:%M:%SZ)"
  find "$dir" -type f ! -name '*.part' -print0 | sort -z | while IFS= read -r -d '' f; do
    printf '%s\t%s\t%s\t%s\n' "${f#$ROOT/}" "$(stat -c %s "$f")" "$(sha256sum "$f" | cut -d' ' -f1)" "$now" >> "$out"
  done
  echo "manifest -> $out"
}

norman() {
  local B=https://ftp.ncbi.nlm.nih.gov/geo/series/GSE133nnn/GSE133344/suppl
  local D="$RAW/norman2019"
  # Filtered (cell-called) expression matrix + the published per-cell guide identities.
  # The 10 GB GSE133344_RAW.tar (per-lane raw matrices) and the raw_* matrix are NOT
  # needed: the filtered matrix and identities are the published analysis input.
  for f in GSE133344_filtered_matrix.mtx.gz \
           GSE133344_filtered_genes.tsv.gz \
           GSE133344_filtered_barcodes.tsv.gz \
           GSE133344_filtered_cell_identities.csv.gz ; do
    fetch "$B/$f" "$D"
  done
  manifest norman2019 "$D"
}

yao() {
  local D="$RAW/yao2024"
  # Conventional low-MOI CRISPRi (GSM6858449) and guide-pooled high-MOI CRISPRi
  # (GSM6858450), plus the published FR-Perturb effect sizes and perturbation lists.
  # The .rds mirrors of the .h5ad files and the 5.8 GB series tar are skipped.
  local B49=https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM6858nnn/GSM6858449/suppl
  local B50=https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM6858nnn/GSM6858450/suppl
  for f in GSM6858449_KD_conventional.h5ad.gz \
           GSM6858449_KD_conventional_perturbations.txt.gz \
           GSM6858449_KD_conventional_FRPerturb_effect_sizes.csv.gz ; do
    fetch "$B49/$f" "$D"
  done
  for f in GSM6858450_KD_guide_pooled.h5ad.gz \
           GSM6858450_KD_guide_pooled_perturbations.txt.gz \
           GSM6858450_KD_guide_pooled_FRPerturb_effect_sizes.csv.gz ; do
    fetch "$B50/$f" "$D"
  done
  manifest yao2024 "$D"
}

wessels() {
  local B=https://ftp.ncbi.nlm.nih.gov/geo/series/GSE213nnn/GSE213957/suppl
  local D="$RAW/wessels2023"
  # THP-1 CaRPool-seq (Cas13d, combinatorial gRNA arrays) counts + per-cell metadata,
  # and the combinatorial pooled-screen bulk counts.
  for f in GSE213957_THP1-CaRPool-seq_and_GSE213957_HEX293FTstabRNA.tar.gz \
           GSE213957_THP1-CaRPool-seq.metadata.tsv.gz \
           GSE213957_THP1_Cas13d_combinatorial_pooledScreen.counts.csv.gz \
           GSE213957_THP1_Cas13d_pooledScreen.counts.csv.gz ; do
    fetch "$B/$f" "$D"
  done
  manifest wessels2023 "$D"
}

case "${1:-all}" in
  norman) norman ;;
  yao) yao ;;
  wessels) wessels ;;
  all) norman; yao; wessels ;;
  *) echo "usage: $0 [norman|yao|wessels|all]" >&2; exit 2 ;;
esac
echo "[$(date -Is)] done"
