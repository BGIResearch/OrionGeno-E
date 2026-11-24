#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "$SCRIPT_DIR/.." && pwd)"
cd "$SCRIPT_DIR"

SNAKEMAKE_BIN="${SNAKEMAKE_BIN:-snakemake}"
SNAKEFILE="${SNAKEFILE:-Snakefile}"
DEFAULT_CONFIGFILE="config/evidence_merge.local.yaml"
CONFIGFILE="${CONFIGFILE:-$DEFAULT_CONFIGFILE}"
PROFILE="${PROFILE:-profiles/local}"
LOCK_DIR=".snakemake/locks"

if [[ "$CONFIGFILE" == "$DEFAULT_CONFIGFILE" ]] && [[ ! -f "$CONFIGFILE" ]]; then
  CONFIGFILE="config/evidence_merge.yaml"
fi

export PYTHONPATH="$REPO_ROOT${PYTHONPATH:+:$PYTHONPATH}"

require_command() {
  local command_name="$1"
  local hint="$2"
  if ! command -v "$command_name" >/dev/null 2>&1; then
    echo "Required command not found on PATH: $command_name" >&2
    echo "$hint" >&2
    exit 127
  fi
}

require_file() {
  local path="$1"
  local label="$2"
  if [[ ! -f "$path" ]]; then
    echo "Required $label file not found: $path" >&2
    exit 2
  fi
}

require_dir() {
  local path="$1"
  local label="$2"
  if [[ ! -d "$path" ]]; then
    echo "Required $label directory not found: $path" >&2
    exit 2
  fi
}

has_locks() {
  [[ -d "$LOCK_DIR" ]] && [[ -n "$(find "$LOCK_DIR" -mindepth 1 -print -quit 2>/dev/null)" ]]
}

has_active_snakemake() {
  command -v pgrep >/dev/null 2>&1 || return 1
  pgrep -x snakemake >/dev/null 2>&1 \
    || pgrep -af "[ /]snakemake([[:space:]]|$)" >/dev/null 2>&1 \
    || pgrep -af "[p]ython.*-m[[:space:]]+snakemake" >/dev/null 2>&1
}

is_dry_run() {
  for arg in "$@"; do
    case "$arg" in
      -n|--dry-run|--dryrun)
        return 0
        ;;
    esac
  done
  return 1
}

check_required_tools() {
  local missing=0
  for prog in diamond; do
    if ! command -v "$prog" >/dev/null 2>&1; then
      echo "Required workflow tool not found on PATH: $prog" >&2
      missing=1
    fi
  done
  if [[ "$missing" -ne 0 ]]; then
    echo "Activate/update the OrionGeno environment before running production jobs." >&2
    exit 127
  fi
}

needs_required_tools() {
  local saw_target=0
  for arg in "$@"; do
    [[ "$arg" == -* ]] && continue
    saw_target=1
    case "$arg" in
      bam_preflight|workflow_benchmark_summary|workflow_failure_diagnostics|workflow_environment_report)
        ;;
      workflow_config_report)
        ;;
      *)
        return 0
        ;;
    esac
  done
  [[ "$saw_target" -eq 0 ]]
}

print_run_context() {
  local snakemake_version=""
  local diamond_version=""
  snakemake_version="$("$SNAKEMAKE_BIN" --version 2>/dev/null | head -n 1 || true)"
  if command -v diamond >/dev/null 2>&1; then
    diamond_version="$(diamond --version 2>/dev/null | head -n 1 || true)"
  fi

  echo "OrionGeno workflow context:"
  echo "  workflow_dir: $SCRIPT_DIR"
  echo "  repo_root: $REPO_ROOT"
  echo "  snakefile: $SNAKEFILE"
  echo "  configfile: $CONFIGFILE"
  echo "  profile: $PROFILE"
  echo "  snakemake: ${snakemake_version:-unknown}"
  echo "  diamond: ${diamond_version:-not on PATH}"
}

require_command "$SNAKEMAKE_BIN" "Activate an environment with Snakemake before running this wrapper."
require_file "$SNAKEFILE" "Snakefile"
require_file "$CONFIGFILE" "config"
require_dir "$PROFILE" "profile"

snakemake_args=(
  -s "$SNAKEFILE"
  --configfile "$CONFIGFILE"
  --profile "$PROFILE"
)

# Derive total --cores from the config's `threads` so a single threads: N really
# gives the run N cores (otherwise the profile's cores: cap wins and per-tool
# thread requests are scaled down). Skipped if the user passes --cores/-c/-j.
user_set_cores=0
for arg in "$@"; do
  case "$arg" in
    --cores|--cores=*|-c|-c=*|--jobs|--jobs=*|-j|-j=*) user_set_cores=1 ;;
  esac
done
if [[ "$user_set_cores" -eq 0 ]]; then
  CONFIG_THREADS="$(
    "$SNAKEMAKE_BIN" --version >/dev/null 2>&1
    python3 - "$CONFIGFILE" "$SCRIPT_DIR/config/evidence_merge.yaml" <<'PYEOF' 2>/dev/null || true
import sys
try:
    import yaml
except Exception:
    sys.exit(0)
def load(path):
    try:
        with open(path) as fh:
            return yaml.safe_load(fh) or {}
    except Exception:
        return {}
defaults = load(sys.argv[2])
override = load(sys.argv[1])
# The total budget is independent of any single evidence job's thread request.
v = override.get("threads", defaults.get("threads"))
try:
    val = int(v)
except (TypeError, ValueError):
    val = None
if val and val > 0:
    print(val)
PYEOF
  )"
  if [[ -n "$CONFIG_THREADS" ]]; then
    snakemake_args+=(--cores "$CONFIG_THREADS")
    echo "  cores: $CONFIG_THREADS (from config threads)"
  fi
fi

user_args=("$@")
memory_budget="$(python3 - "$CONFIGFILE" <<'PYEOF'
import sys
import yaml
from oriongeno.memory_budget import workflow_memory_mb
with open(sys.argv[1]) as stream:
    config = yaml.safe_load(stream) or {}
print(workflow_memory_mb(config.get("memory_mb", "auto")))
PYEOF
)"
# Preserve other user resources; cap an explicit memory budget to current headroom.
resource_position=-1
memory_position=-1
for i in "${!user_args[@]}"; do
  case "${user_args[$i]}" in
    --resources=mem_mb=*) resource_position="$i"; memory_position="$i" ;;
    --resources|--resources=*) resource_position="$i" ;;
    mem_mb=*) memory_position="$i" ;;
  esac
done
if [[ "$memory_position" -ge 0 ]]; then
  requested_memory="${user_args[$memory_position]##*mem_mb=}"
  if [[ ! "$requested_memory" =~ ^[1-9][0-9]*$ ]]; then
    echo "--resources mem_mb must be a positive integer" >&2
    exit 2
  fi
  (( requested_memory < memory_budget )) && memory_budget="$requested_memory"
  if [[ "${user_args[$memory_position]}" == --resources=* ]]; then
    user_args[$memory_position]="--resources=mem_mb=$memory_budget"
  else
    user_args[$memory_position]="mem_mb=$memory_budget"
  fi
elif [[ "$resource_position" -ge 0 ]]; then
  i=$((resource_position + 1))
  user_args=("${user_args[@]:0:$i}" "mem_mb=$memory_budget" "${user_args[@]:$i}")
else
  snakemake_args+=(--resources "mem_mb=$memory_budget")
fi
snakemake_args+=(--default-resources mem_mb=2048)
echo "  memory budget: $memory_budget MB (80% of available host/cgroup memory, capped by memory_mb)"
set -- "${user_args[@]}"

print_run_context

if ! is_dry_run "$@" && needs_required_tools "$@"; then
  check_required_tools
fi

if has_locks; then
  if has_active_snakemake; then
    echo "Found Snakemake locks and an active Snakemake process; refusing to unlock." >&2
    echo "Wait for the active run to finish, then re-run the same command." >&2
    exit 2
  fi
  echo "Found stale Snakemake locks; unlocking before resume." >&2
  "$SNAKEMAKE_BIN" "${snakemake_args[@]}" --unlock
fi

exec "$SNAKEMAKE_BIN" "${snakemake_args[@]}" "$@"
