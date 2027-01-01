#!/bin/bash
# publish.sh <ERF checkout>: copies the scripts, input files, scores and small figures tracked here to <checkout>/boundary_study.  Leaves out the draft, the reading notes and the planning notes.
set -e; cd "$(dirname "$0")/.."; T=$(realpath "$1")/boundary_study; [ -e "$1/CMakeLists.txt" ]; rm -rf "$T"; mkdir "$T"
git ls-files -z | grep -zvE '^(\.gitignore|lit/|theory/NOTES\.md|paper/)' | tar --null -T - -cf - | tar -xf - -C "$T"
mkdir "$T/paper"; cp paper/tables.py paper/table6.py paper/rain_tables.md "$T/paper/"; echo "$(find "$T" -type f | wc -l) files, $(du -sh "$T" | cut -f1)"
