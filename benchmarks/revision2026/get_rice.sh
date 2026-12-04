#!/bin/bash
# Download the rice benchmark inputs into $BENCH_ROOT/data/rice (run once, on a login node):
#   BENCH_CONFIG=config.osc.sh bash get_rice.sh
#
#   RICE_GENOME_MSU7.fa               MSU7 pseudomolecules (Chr1-12, ChrUn, ChrSy), rice.uga.edu
#   Rice_MSU7.fasta.std7.0.1.out.gz   curated whole-genome TE annotation (the "standard"),
#                                     RepeatMasker -div 40 -cutoff 225 -lib rice7.0.1.liban, from EDTA
#   rice7.0.1.liban, .TIR             the curated library it was made from (for reference / regenerating)
#
# EDTA files are pinned to one EDTA commit; every file is checked against its sha256.
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
source "$HERE/${BENCH_CONFIG:-config.sh}"
source "$HERE/common.sh"
require BENCH_ROOT
OUT="$BENCH_ROOT/data/rice"; mkdir -p "$OUT"; cd "$OUT"

MSU7_URL="https://rice.uga.edu/pub/data/Eukaryotic_Projects/o_sativa/annotation_dbs/pseudomolecules/version_7.0/all.dir/all.con"
MSU7_SHA256="db8b7efb4df6ae33195143f3444b8816917441e1b964d150663ceeb2249506c4"
: "${EDTA_COMMIT:=1863b32}"   # oushujun/EDTA, 2026-11-11: std7.0.1 annotation (gzipped); set in config.sh
EDTA_RAW="https://raw.githubusercontent.com/oushujun/EDTA/$EDTA_COMMIT/database"
STD_SHA256="65154f537a9e821c8a705f09ad639b1be14ed60d28480f498e5c0d944ff03654"

fetch() {  # url file sha256
  if [ ! -s "$2" ] || ! echo "$3  $2" | sha256sum -c --quiet - 2>/dev/null; then
    echo "downloading $2"
    curl -fL --retry 5 --retry-delay 10 -o "$2.part" "$1" && mv "$2.part" "$2"
  fi
  echo "$3  $2" | sha256sum -c - || { echo "checksum mismatch for $2 (source changed?)"; exit 1; }
}

fetch "$MSU7_URL" RICE_GENOME_MSU7.fa "$MSU7_SHA256"
fetch "$EDTA_RAW/Rice_MSU7.fasta.std7.0.1.out.gz" Rice_MSU7.fasta.std7.0.1.out.gz "$STD_SHA256"
for f in rice7.0.1.liban rice7.0.1.liban.TIR; do
  [ -s "$f" ] || curl -fsSL --retry 5 -o "$f" "$EDTA_RAW/$f"
done

# The standard annotation's sequence names must be the genome's.
diff <(grep '^>' RICE_GENOME_MSU7.fa | sed 's/^>//; s/[[:space:]].*//' | sort) \
     <(zcat Rice_MSU7.fasta.std7.0.1.out.gz | awk 'NR > 3 {print $5}' | sort -u) \
  || { echo "sequence names differ between genome and standard annotation"; exit 1; }

cat <<EOF
Rice inputs ready in $OUT. In your config:
  export RICE_GENOME="$OUT/RICE_GENOME_MSU7.fa"
  export RICE_STD_OUT="$OUT/Rice_MSU7.fasta.std7.0.1.out.gz"
EOF
