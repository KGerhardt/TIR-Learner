#!/bin/bash
# Download the Anvil timing genomes (timing_genomes.tsv) from the VGP Phase 1 table and
# write $GENOMES_TSV for timing.sbatch. Run once, on a login node:
#   BENCH_CONFIG=config.anvil.sh bash get_vgp.sh
# Files: $BENCH_ROOT/data/vgp/<name>.fa, plus MANIFEST.tsv (accession, URL, bytes, sha256).
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
source "$HERE/${BENCH_CONFIG:-config.sh}"
source "$HERE/common.sh"
require BENCH_ROOT
VGP_COMMIT="ca00d26"      # VGP/vgp-phase1, 2025-12-23
TABLE_URL="https://raw.githubusercontent.com/VGP/vgp-phase1/$VGP_COMMIT/URL.download.table.tsv"
OUT="$BENCH_ROOT/data/vgp"; mkdir -p "$OUT"; cd "$OUT"
[ -s URL.download.table.tsv ] || curl -fsSL -o URL.download.table.tsv "$TABLE_URL"

: > genomes.tsv.new
grep -v '^#' "$HERE/timing_genomes.tsv" | while IFS=$'\t' read -r name acc size clade species; do
  [ -n "$name" ] || continue
  url=$(awk -F'\t' -v a="$acc" '$1 == a {print $2; exit}' URL.download.table.tsv)
  [ -n "$url" ] || { echo "$acc not in the VGP table"; exit 1; }
  if [ ! -s "$name.fa" ]; then
    echo "downloading $name ($acc, ~$size Gb)"
    curl -fL --retry 5 --retry-delay 10 -s -o "$name.fa.gz.part" "$url"
    gunzip -c "$name.fa.gz.part" > "$name.fa.part" && mv "$name.fa.part" "$name.fa" && rm "$name.fa.gz.part"
  fi
  printf '%s\t%s\t%s\n' "$name" "$OUT/$name.fa" none >> genomes.tsv.new
done
mv genomes.tsv.new "$GENOMES_TSV"

# Record exactly what was downloaded (the UCSC hub publishes no checksums).
printf 'name\taccession\tbytes\tsequences\tsha256\n' > MANIFEST.tsv
grep -v '^#' "$HERE/timing_genomes.tsv" | while IFS=$'\t' read -r name acc _; do
  [ -n "$name" ] || continue
  printf '%s\t%s\t%s\t%s\t%s\n' "$name" "$acc" "$(stat -c %s "$name.fa")" "$(grep -c '^>' "$name.fa")" \
    "$(sha256sum "$name.fa" | cut -d' ' -f1)" >> MANIFEST.tsv
done
column -t MANIFEST.tsv
echo "wrote $GENOMES_TSV"
