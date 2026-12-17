#!/bin/sh
# Rebuild with pdflatex in the dedicated Part VI B scratch directory.
set -eu
cd "$(dirname "$0")/.."
export SOURCE_DATE_EPOCH=1797379200
export FORCE_SOURCE_DATE=1
export TZ=UTC
dir=.scratch/tex
mkdir -p "$dir"
if [ "$#" = 0 ]; then set -- Technical-VI-B K-VI-B; fi
for doc do
    case "$doc" in
        Technical-VI-B|K-VI-B) ;;
        *) echo "Unknown paper" >&2; exit 2 ;;
    esac
    for pass in 1 2 3; do
        pdflatex -interaction=nonstopmode -halt-on-error -file-line-error -no-shell-escape \
            -output-directory="$dir" "$doc.tex" > "$dir/$doc-build-$pass.txt" || {
            tail -24 "$dir/$doc-build-$pass.txt"
            exit 1
        }
    done
    if grep -nE 'Warning:|Underfull|Overfull|Missing character|^!|LaTeX Error|Rerun to get' \
        "$dir/$doc.log"; then
        echo "Typesetting issues remain in $doc" >&2
        exit 1
    fi
    if [ "${VIB_STAGE_ONLY:-0}" != "1" ]; then cp "$dir/$doc.pdf" "$doc.pdf"; fi
    grep 'Output written on' "$dir/$doc.log"
done
