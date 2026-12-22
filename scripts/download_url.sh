#!/usr/bin/env bash
# Resumable download helper: download_url.sh URL OUT_PATH
set -eu
URL="$1"
OUT="$2"
mkdir -p "$(dirname "$OUT")"
# curl resume; retry on transient errors including transfer closed
curl -L --fail --retry 10 --retry-delay 10 --retry-all-errors \
  -C - -o "$OUT" "$URL"
