#!/usr/bin/env bash
# build_docs.sh -- make the .tex and .pdf versions of Markdown documents of PROJECT axion_composite.
#
# Rule C4 of the author: every Markdown document exists also as LaTeX (.tex) and as PDF.
# The .md file is the SOURCE, edited by hand (or assembled by code/scripts/assemble.py from a
# file docs_src/<name>.src.md that holds placeholders for computed numbers).  This script
#   1. runs the claims gate code/scripts/claims_gate.py on each document (rule E3: the build
#      FAILS if a claim of the document has no entry in the claims ledger);
#   2. converts the .md into .tex with code/scripts/md2tex.py;
#   3. compiles the .tex twice with XeLaTeX (the second pass completes the table of contents);
#   4. fails if LaTeX reports an error, and reports every overfull line.
#
# Usage (from any folder):
#     bash code/scripts/build_docs.sh                 # every document of the project
#     bash code/scripts/build_docs.sh docs/X.md ...   # the named documents
#
# Requires: python3 (standard library only), XeLaTeX of TeX Live (fonts DejaVu and
# Latin Modern Math).  Each XeLaTeX run is limited to 300 seconds (the author's rule A5
# limits any stage to 360 seconds).
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
cd "$ROOT"
DOCS=()
if [ "$#" -gt 0 ]; then
  DOCS=("$@")
else
  while IFS= read -r f; do DOCS+=("$f"); done < <(
    { ls README.md 2>/dev/null; find docs provenance ledger -name '*.md' 2>/dev/null; } | sort)
fi
FAIL=0
for md in "${DOCS[@]}"; do
  dir="$(dirname "$md")"; base="$(basename "$md" .md)"
  echo "=== $md"
  if ! python3 code/scripts/claims_gate.py "$md"; then
    echo "GATE FAILED: $md"; FAIL=1; continue
  fi
  python3 code/scripts/md2tex.py "$md" "$dir/$base.tex"
  ( cd "$dir"
    for pass in 1 2; do
      if ! timeout 300 xelatex -interaction=nonstopmode -halt-on-error "$base.tex" > /dev/null 2>&1; then
        echo "LATEX ERROR in $md (pass $pass); see $dir/$base.log"; grep -n -A3 '^!' "$base.log" | head -20; exit 1
      fi
    done
    n=$(grep -c 'Overfull \\hbox' "$base.log" || true)
    if [ "$n" != "0" ]; then echo "  overfull lines: $n"; grep 'Overfull \\hbox' "$base.log" | head -5; fi
    echo "  ok: $dir/$base.pdf ($(grep -o '[0-9]* pages' "$base.log" | tail -1))"
  ) || FAIL=1
done
exit $FAIL
