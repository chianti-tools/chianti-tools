#!/usr/bin/env bash
# Build the committed LaTeX/EPS guide, without atomic data or Sphinx LaTeX.
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
if (( $# != 1 )); then
  echo "usage: $0 OUTPUT.pdf" >&2; exit 2
fi
OUTPUT="$(realpath -m "$1")"
mkdir -p "$(dirname "$OUTPUT")"
TMP="$(mktemp -d "$ROOT/.print-pdf-XXXXXXXX")"
trap 'rm -rf "$TMP"' EXIT
cd "$ROOT/docs/latex"
for pass in 1 2 3; do
  latex -interaction=nonstopmode -halt-on-error -output-directory="$TMP" user_guide.tex > "$TMP/pass-$pass.log" 2>&1 || { cat "$TMP/pass-$pass.log"; exit 1; }
done
if grep -Eqi 'undefined references|Reference .* undefined|multiply-defined labels' "$TMP/pass-3.log"; then
  cat "$TMP/pass-3.log"; exit 1
fi
export TEXPSHEADERS="$TMP:${TEXPSHEADERS:-}:"
# A normally installed TeX Live uses its configured font maps. Optional
# local overrides permit testing on a deliberately minimal TeX installation.
MAP_ARGS=()
if [[ -n "${CT_DVIPS_MAPS:-}" ]]; then
  for map in $CT_DVIPS_MAPS; do MAP_ARGS+=(-u "+$map"); done
fi
dvips "${MAP_ARGS[@]}" -o "$TMP/user_guide.ps" "$TMP/user_guide.dvi" > "$TMP/dvips.log" 2>&1 || { cat "$TMP/dvips.log"; exit 1; }
if grep -Eqi 'left blank|could not find|cannot open encoding|not found|bad output' "$TMP/dvips.log"; then
  cat "$TMP/dvips.log"; exit 1
fi
ps2pdf "$TMP/user_guide.ps" "$TMP/user_guide.pdf"
test -s "$TMP/user_guide.pdf"
cp "$TMP/user_guide.pdf" "$OUTPUT"
echo "Built $OUTPUT"
