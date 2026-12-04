#!/bin/bash
# Bundle the small result files the paper figures are drawn from, for copying to the figures/ record.
#   BENCH_CONFIG=config.osc.sh bash bundle_figure_inputs.sh
# Writes $BENCH_ROOT/figure_inputs_<date>.tar.gz with:
#   timing/<genome>/<v3|v4>/{stage_timings.tsv, run_info.txt, time_v.txt, failed.txt}   (and timing_shrimp/, Fig 2A)
#   genome_sizes.tsv   (name, bp; summed from the FASTAs in genomes.tsv, cached in $BENCH_ROOT)
#   genomes_MANIFEST.tsv  (accession, URL, bytes, sha256 of each genome download)
#   rice/<tool>/{run_info.txt, time_v.txt, eval/*.lib.report}   (when present)
#   r1p4/<run>/{superfamily_counts.tsv, run_info.txt}            (when present)
# The copies are redacted for the public repo: $BENCH_ROOT, $SHRIMP_SRC and $HOME become those names, and the
# archive is refused if an OSC or ACCESS allocation code or the user name is still in it.
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
source "$HERE/${BENCH_CONFIG:-config.sh}"
source "$HERE/common.sh"
require BENCH_ROOT
cd "$BENCH_ROOT"

SIZES="$BENCH_ROOT/genome_sizes.tsv"; touch "$SIZES"
cat "$GENOMES_TSV" $([ -s "$SHRIMP_TSV" ] && echo "$SHRIMP_TSV") | grep -v '^\s*\(#\|$\)' | while IFS=$'\t' read -r name fasta species; do
  awk -F'\t' -v n="$name" '$1 == n {f = 1} END {exit !f}' "$SIZES" && continue
  echo "sizing $name"
  printf '%s\t%s\n' "$name" "$(awk '!/^>/ {n += length($0)} END {print n}' "$fasta")" >> "$SIZES"
done

STAGE="$(mktemp -d)"; trap 'rm -rf "$STAGE"' EXIT
cp "$SIZES" "$STAGE/genome_sizes.tsv"
[ -s data/vgp/MANIFEST.tsv ] && cp data/vgp/MANIFEST.tsv "$STAGE/genomes_MANIFEST.tsv"
[ -s data/shrimp/MANIFEST.tsv ] && cp data/shrimp/MANIFEST.tsv "$STAGE/shrimp_MANIFEST.tsv"
DIRS=(); for d in timing timing_shrimp rice r1p4; do [ -d "$d" ] && DIRS+=("$d"); done
[ ${#DIRS[@]} -gt 0 ] || { echo "no timing, rice or r1p4 results under $BENCH_ROOT"; exit 1; }
find "${DIRS[@]}" -maxdepth 4 \( -path '*/result' -o -path '*/hite_out' -o -path '*/mt' \) -prune -o -type f \
     \( -name stage_timings.tsv -o -name run_info.txt -o -name time_v.txt -o -name '*.lib.report' \
        -o -name superfamily_counts.tsv -o -name versions.txt -o -name failed.txt \) -print \
  | while read -r f; do mkdir -p "$STAGE/$(dirname "$f")"; cp "$f" "$STAGE/$f"; done
redact=(-e "s#$BENCH_ROOT#\$BENCH_ROOT#g" -e "s#$HOME#\$HOME#g")
[ -n "${SHRIMP_SRC:-}" ] && redact+=(-e "s#${SHRIMP_SRC%/}#\$SHRIMP_SRC#g")
find "$STAGE" -type f -exec sed -i "${redact[@]}" {} +
if left=$(grep -rlE "PAS[0-9]{4}|bio[0-9]{6}|$(id -un)" "$STAGE"); then
  echo "allocation code or user name left in (not bundled):"; sed "s#$STAGE/##" <<< "$left"
  grep -rhoE ".{0,40}(PAS[0-9]{4}|bio[0-9]{6}|$(id -un)).{0,40}" "$STAGE" | sort -u | head; exit 1
fi
OUT="$BENCH_ROOT/figure_inputs_$(date +%Y%m%d_%H%M).tar.gz"
tar -C "$STAGE" -czf "$OUT" .
echo "$OUT ($(tar -tzf "$OUT" | grep -c -v '/$') files)"
