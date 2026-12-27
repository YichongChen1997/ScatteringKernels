#!/usr/bin/env bash
# Rebuilds the figures of README.md:  bash docs/figures/make_figs.sh
#   chain.tex -> chain_light.svg, chain_dark.svg (GitHub picks one by colour scheme)
# Needs pdflatex with TikZ and the newtx fonts, and pdftocairo (poppler).
# KEEP_PDF=dir keeps the two PDFs as well.
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
work="$(mktemp -d)"
trap 'rm -rf "$work"' EXIT
cp "$here/chain.tex" "$work/"
cd "$work"
for theme in light dark; do
  job="chain_$theme"
  if ! pdflatex -interaction=nonstopmode -halt-on-error -jobname="$job" \
        "\\def\\figtheme{$theme}\\input{chain.tex}" > "$job.out" 2>&1; then
    tail -n 30 "$job.out"
    exit 1
  fi
  pdftocairo -svg "$job.pdf" "$here/$job.svg"
  if [ -n "${KEEP_PDF:-}" ]; then cp "$job.pdf" "$KEEP_PDF/"; fi
  echo "wrote $here/$job.svg"
done
