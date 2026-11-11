#!/bin/sh
set -eu
paper_dir="$1"
sh "$paper_dir/build.sh"
# A successful TeX exit alone can hide unresolved citations or layout warnings.
if grep -E 'LaTeX Warning:|Package .* Warning:|Overfull \\hbox|Underfull \\hbox' "$paper_dir"/*.log; then
    echo 'Resolve manuscript build warnings.' >&2
    exit 1
fi
test -s "$paper_dir/heap-inversions.pdf"
pdftotext "$paper_dir/heap-inversions.pdf" - | grep -qi 'Panholzer'
pdftotext "$paper_dir/heap-inversions.pdf" - | grep -qi 'Holmgren'
