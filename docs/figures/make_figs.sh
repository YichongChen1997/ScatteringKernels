#!/usr/bin/env bash
# Rebuilds the figures of README.md and README_zh-CN.md:  bash docs/figures/make_figs.sh
#   banner.tex -> banner_light.svg, banner_dark.svg   (lobe from banner_data.py)
#   chain.tex  -> chain_light.svg,  chain_dark.svg
# GitHub picks the light or the dark file by the colour scheme of the reader.
# Needs python3, pdflatex with TikZ and the newtx fonts, and pdftocairo (poppler).
# KEEP_PDF=dir keeps the PDFs as well.
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
work="$(mktemp -d)"
trap 'rm -rf "$work"' EXIT
cp "$here/banner.tex" "$here/chain.tex" "$work/"
python3 "$here/banner_data.py" "$work"
cd "$work"
for fig in banner chain; do
  for theme in light dark; do
    job="${fig}_$theme"
    if ! pdflatex -interaction=nonstopmode -halt-on-error -jobname="$job" \
          "\\def\\figtheme{$theme}\\input{$fig.tex}" > "$job.out" 2>&1; then
      tail -n 30 "$job.out"
      exit 1
    fi
    pdftocairo -svg "$job.pdf" "$here/$job.svg"
    if [ -n "${KEEP_PDF:-}" ]; then cp "$job.pdf" "$KEEP_PDF/"; fi
    echo "wrote $here/$job.svg"
  done
done
