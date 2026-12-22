#!/usr/bin/env bash
set -euo pipefail

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
TMP_ROOT="$(mktemp -d)"
trap 'rm -rf "$TMP_ROOT"' EXIT

mkdir -p "$TMP_ROOT/scripts"
cat > "$TMP_ROOT/scripts/run_pipeline.sh" <<'EOF'
#!/usr/bin/env bash
set -eu
echo "$1" >> "${CALL_LOG:?}"
if [[ "${FAIL_HOST:-0}" == "1" && "$1" == "host_summary" ]]; then
  exit 17
fi
EOF
chmod +x "$TMP_ROOT/scripts/run_pipeline.sh"

CALL_LOG="$TMP_ROOT/calls.log" \
SNPS_REPO_ROOT="$TMP_ROOT" \
bash "$REPO_ROOT/scripts/run_host_then_all.sh"

printf 'host_summary\nall\n' > "$TMP_ROOT/expected.log"
diff -u "$TMP_ROOT/expected.log" "$TMP_ROOT/calls.log"

: > "$TMP_ROOT/calls.log"
if CALL_LOG="$TMP_ROOT/calls.log" \
  FAIL_HOST=1 \
  SNPS_REPO_ROOT="$TMP_ROOT" \
  bash "$REPO_ROOT/scripts/run_host_then_all.sh"; then
  echo "expected host-summary failure to stop the orchestrator" >&2
  exit 1
fi
printf 'host_summary\n' > "$TMP_ROOT/expected.log"
diff -u "$TMP_ROOT/expected.log" "$TMP_ROOT/calls.log"

grep -q 'SNPS_LINUX_TMP' "$REPO_ROOT/workflow/rules/host.smk"
grep -q 'run_host_then_all.sh' "$REPO_ROOT/scripts/launch_detached.sh"
grep -q 'run_host_then_all.sh' "$REPO_ROOT/scripts/weekend_monitor.sh"

echo "host-first launch tests passed"
