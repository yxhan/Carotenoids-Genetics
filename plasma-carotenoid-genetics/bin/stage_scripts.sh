#!/usr/bin/env bash
# Many legacy scripts call each other as  ${PROJECT_DIR}/scripts/<name>  or  ../scripts/<name>
# (a single flat scripts directory next to the data). To keep the original code unchanged, this
# helper copies every script of this repository into that flat layout under their ORIGINAL names.
set -euo pipefail
REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
[ -f "$REPO_ROOT/config/config.sh" ] && . "$REPO_ROOT/config/config.sh"
: "${PROJECT_DIR:?set PROJECT_DIR in config/config.sh}"
mkdir -p "$PROJECT_DIR/scripts"
tail -n +2 "$REPO_ROOT/docs/script_provenance.tsv" | while IFS=$'\t' read -r path original; do
  cp "$REPO_ROOT/$path" "$PROJECT_DIR/scripts/$original"
done
echo "Staged $(tail -n +2 "$REPO_ROOT/docs/script_provenance.tsv" | wc -l) scripts into $PROJECT_DIR/scripts"
