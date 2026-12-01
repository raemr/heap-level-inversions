#!/bin/sh
# Build the manuscript in a scratch copy and check the committed PDF against it.
# The committed PDF is never overwritten here, so a stale PDF cannot pass.
# Comparison uses page count and extracted text (pdfinfo/pdftotext), not bytes,
# because byte equality depends on the TeX Live version.
set -eu
paper_dir="$1"
root="$(cd "$(dirname "$0")/.." && pwd)"
work="$(mktemp -d)"
trap 'rm -rf "$work"' EXIT
cp -R "$paper_dir"/. "$work"/
sh "$work/build.sh"
# A successful TeX exit alone can hide unresolved citations or layout warnings.
if grep -E 'LaTeX Warning:|Package .* Warning:|Overfull \\hbox|Underfull \\hbox' "$work"/*.log; then
    echo 'Resolve manuscript build warnings.' >&2
    exit 1
fi
mkdir -p "$root/.verify-logs"
for fresh in "$work"/*.pdf; do
    name="$(basename "$fresh")"
    committed="$paper_dir/$name"
    test -s "$committed" || { echo "Missing committed $committed" >&2; exit 1; }
    cp "$fresh" "$root/.verify-logs/fresh-$name"
    pdftotext -layout "$fresh" "$work/fresh.txt"
    pdftotext -layout "$committed" "$work/committed.txt"
    fresh_pages="$(pdfinfo "$fresh" | sed -n 's/^Pages: *//p')"
    committed_pages="$(pdfinfo "$committed" | sed -n 's/^Pages: *//p')"
    if [ "$fresh_pages" != "$committed_pages" ] || ! cmp -s "$work/fresh.txt" "$work/committed.txt"; then
        diff "$work/committed.txt" "$work/fresh.txt" | head -20 >&2 || true
        echo "Committed $committed is stale: rebuild with build.sh and commit the PDF." >&2
        exit 1
    fi
done
pdftotext "$paper_dir/heap-inversions.pdf" - | grep -qi 'Panholzer'
pdftotext "$paper_dir/heap-inversions.pdf" - | grep -qi 'Holmgren'
