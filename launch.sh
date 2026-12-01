#!/bin/bash
# RNAseq Bench launcher (shared by "RNAseq Bench.app" and "Start RNAseq Bench.command").
#   MODE=gui       -> notifications + a small "running" dialog with a Quit button (used by the .app)
#   MODE=terminal  -> prints everything to the Terminal window and runs the server in the foreground
# Environment lives in ~/Library/Application Support/RNAseqBench (venv, jobs, settings, log).
set -u
# If macOS started us under Rosetta (Intel translation) on an Apple-Silicon Mac, restart natively:
# otherwise pip installs Intel packages, several of which have to be compiled and fail.
if [ "$(sysctl -n sysctl.proc_translated 2>/dev/null)" = "1" ] && [ -z "${RB_NATIVE:-}" ]; then
  export RB_NATIVE=1
  exec arch -arm64 /bin/bash "$0" "$@"
fi
MODE="${MODE:-terminal}"
APP_DIR="$(cd "$(dirname "$0")" && pwd)"
HOME_DIR="$HOME/Library/Application Support/RNAseqBench"
VENV="$HOME_DIR/venv"
LOG="$HOME_DIR/rnaseq-bench.log"
PORT="${PORT:-8765}"
VERSION="$(cat "$APP_DIR/VERSION" 2>/dev/null || echo dev)"
# one-time migration from the old name: analyses and settings come along, the package environment is
# rebuilt (a Python venv cannot be moved — it hard-codes its original path)
OLD_DIR="$HOME/Library/Application Support/TranscriptLens"
if [ ! -d "$HOME_DIR" ] && [ -d "$OLD_DIR" ]; then
  mkdir -p "$HOME_DIR"
  for item in jobs transcript-lens.log; do [ -e "$OLD_DIR/$item" ] && mv "$OLD_DIR/$item" "$HOME_DIR/" 2>/dev/null; done
fi
mkdir -p "$HOME_DIR"
ARCH="$(uname -m)"
export TL_HOME="$HOME_DIR"
export PATH="/opt/homebrew/bin:/usr/local/bin:/Library/Frameworks/Python.framework/Versions/3.13/bin:/Library/Frameworks/Python.framework/Versions/3.12/bin:/Library/Frameworks/Python.framework/Versions/3.11/bin:/Library/Frameworks/Python.framework/Versions/3.10/bin:$PATH"
export PYTHONUNBUFFERED=1

log()  { echo "[$(date '+%H:%M:%S')] $*" >>"$LOG"; [ "$MODE" = terminal ] && echo "$*"; }
note() { log "$*"; [ "$MODE" = gui ] && osascript -e "display notification \"$1\" with title \"RNAseq Bench $VERSION\"" >/dev/null 2>&1; }
fail() {
  log "!! $1"
  if [ "$MODE" = gui ]; then
    osascript -e "display dialog \"$1\n\nLog: $LOG\" with title \"RNAseq Bench $VERSION\" buttons {\"Open log\",\"OK\"} default button \"OK\" with icon stop" 2>/dev/null | grep -q "Open log" && open -a Console "$LOG"
  else
    echo; echo "Log: $LOG"; read -r -p "Press Enter to close."
  fi
  exit 1
}

log "=== RNAseq Bench $VERSION starting ($MODE) — app code: $APP_DIR"

# ---- a server already on the port? reuse it if it is this version, otherwise replace it
RUNNING_VER="$(curl -s -m 2 "http://localhost:$PORT/api/settings" 2>/dev/null | sed -n 's/.*"version": *"\([^"]*\)".*/\1/p')"
if [ "${1:-}" = "--selftest" ]; then
  RUNNING_VER=""          # the self-test never touches the port
elif [ -n "$RUNNING_VER" ]; then
  if [ "$RUNNING_VER" = "$VERSION" ]; then
    log "Already running (v$RUNNING_VER) — opening the browser."
    open "http://localhost:$PORT"
    exit 0
  fi
  log "An older RNAseq Bench (v$RUNNING_VER) is on port $PORT — stopping it."
  # only a process *listening* on the port: "lsof -ti tcp:$PORT" also matches the browser's own end of a
  # connection to it, which after the app quits lingers for a while — killing that would close the browser
  lsof -nP -iTCP:"$PORT" -sTCP:LISTEN -t 2>/dev/null | xargs kill 2>/dev/null
  for _ in 1 2 3 4 5 6 7 8 9 10; do curl -s -m 1 "http://localhost:$PORT/api/settings" >/dev/null 2>&1 || break; sleep 1; done
elif lsof -nP -iTCP:"$PORT" -sTCP:LISTEN -t >/dev/null 2>&1; then
  fail "Port $PORT is used by another program. Quit it, or start RNAseq Bench with a different port: PORT=8766 \"$0\""
fi

# ---- find Python 3.10–3.13 (3.14 not yet: harmonypy has no wheel and scanpy import breaks)
PY=""
# Only a Python built for this Mac's chip is acceptable: an Intel build running under Rosetta on an
# Apple-Silicon Mac installs packages that cannot load ("incompatible architecture").
for c in python3.13 python3.12 python3.11 python3.10 python3 \
         /Library/Frameworks/Python.framework/Versions/3.13/bin/python3.13 \
         /Library/Frameworks/Python.framework/Versions/3.12/bin/python3.12 \
         /opt/homebrew/bin/python3.13 /opt/homebrew/bin/python3.12 /opt/homebrew/bin/python3.11 \
         /usr/bin/python3; do
  command -v "$c" >/dev/null 2>&1 || continue
  info=$("$c" -c 'import sys,platform;print(sys.version_info[1], platform.machine())' 2>/dev/null) || continue
  v="${info%% *}"; m="${info##* }"
  if [ "$v" -ge 10 ] && [ "$v" -le 13 ] && [ "$m" = "$ARCH" ]; then PY="$(command -v "$c")"; break; fi
  log "skipping $(command -v "$c") (3.$v, $m; this Mac is $ARCH)"
done
if [ -z "$PY" ]; then
  if [ "$MODE" = gui ]; then
    osascript -e 'display dialog "RNAseq Bench needs Python 3.10–3.13 (3.14 is not supported by the analysis libraries yet).\n\nInstall Python 3.13 from python.org (recommended), or run\n    xcode-select --install\nin Terminal. Then open RNAseq Bench again." with title "RNAseq Bench" buttons {"Open python.org","OK"} default button "OK" with icon caution' 2>/dev/null | grep -q python.org && open "https://www.python.org/downloads/macos/"
    exit 1
  fi
  fail "Python 3.10–3.13 not found (3.14 is not supported by the analysis libraries yet). Install 3.13 from python.org (or: xcode-select --install) and run this again."
fi
log "Python: $PY ($("$PY" --version 2>&1))"

# ---- (re)install packages when the environment is missing or requirements changed
# requirements.txt is split at the "--- optional" marker: the core block must install for the app to
# run at all, the optional block only powers add-ons that degrade to a note, so it is installed
# best-effort and retried on the next launch rather than blocking startup.
CORE_REQ="$HOME_DIR/.core-requirements.txt"
OPT_REQ="$HOME_DIR/.optional-requirements.txt"
mkdir -p "$HOME_DIR"
awk '/^# --- optional/{o=1} !o' "$APP_DIR/requirements.txt" >"$CORE_REQ"
awk '/^# --- optional/{o=1} o'  "$APP_DIR/requirements.txt" >"$OPT_REQ"
REQ_SHA="$(shasum -a 256 "$CORE_REQ" | cut -c1-16)"
OPT_SHA="$(shasum -a 256 "$OPT_REQ" | cut -c1-16)"
# a broken environment (moved folder, wrong chip architecture, deleted base Python) is thrown away and rebuilt
if [ -d "$VENV" ]; then
  vinfo=$("$VENV/bin/python" -c 'import platform,sys;print(platform.machine(), sys.prefix)' 2>/dev/null) || vinfo=""
  # packages installed for the other architecture (from an earlier Rosetta launch) make numpy fail to load
  if [ -n "$vinfo" ] && ! "$VENV/bin/python" -c "import numpy" >/dev/null 2>&1 && [ -d "$VENV/lib" ]; then vinfo=""; fi
  if [ -z "$vinfo" ] || [ "${vinfo%% *}" != "$ARCH" ] || ! "$VENV/bin/pip" --version >/dev/null 2>&1; then
    log "Package environment is unusable (${vinfo:-no python}) — rebuilding it."
    rm -rf "$VENV"
  fi
fi
NEED_INSTALL=0
if [ ! -x "$VENV/bin/python" ]; then NEED_INSTALL=1
elif [ "$(cat "$VENV/.requirements.sha" 2>/dev/null)" != "$REQ_SHA" ]; then NEED_INSTALL=1
elif ! "$VENV/bin/python" -c "import scanpy, pydeseq2, fastapi, reportlab, anthropic, skimage, openpyxl, harmonypy, leidenalg" >/dev/null 2>&1; then NEED_INSTALL=1
fi
NEED_OPTIONAL=0
[ "$(cat "$VENV/.optional.sha" 2>/dev/null)" = "$OPT_SHA" ] || NEED_OPTIONAL=1
if [ "$NEED_INSTALL" = 1 ]; then
  if [ ! -x "$VENV/bin/python" ]; then
    note "First launch: installing analysis packages (3–5 minutes)."
    "$PY" -m venv "$VENV" >>"$LOG" 2>&1 || fail "Could not create a Python environment with $PY."
  else
    note "Updating analysis packages for v$VERSION (1–3 minutes)."
  fi
  if [ "$MODE" = terminal ]; then
    "$VENV/bin/pip" install --upgrade pip 2>&1 | tee -a "$LOG" | grep -v "already satisfied"
    "$VENV/bin/pip" install -r "$CORE_REQ" 2>&1 | tee -a "$LOG" | grep -v "already satisfied"
  else
    "$VENV/bin/pip" install --upgrade pip >>"$LOG" 2>&1
    "$VENV/bin/pip" install -r "$CORE_REQ" >>"$LOG" 2>&1
  fi
  "$VENV/bin/python" -c "import scanpy, pydeseq2, fastapi, reportlab, anthropic, skimage, openpyxl, harmonypy, leidenalg" >>"$LOG" 2>&1 \
    || { rm -f "$VENV/.requirements.sha"; fail "Installing packages failed. Common causes: no internet, or a Python build without SSL. Details are in the log."; }
  echo "$REQ_SHA" >"$VENV/.requirements.sha"
  log "Packages installed."
fi

# ---- expert add-ons: best-effort, never fatal, and never at the cost of the core packages
if [ "$NEED_OPTIONAL" = 1 ]; then
  note "Installing packages for the expert analyses (GSEA, pathway activity, cell-cell communication)."
  # Pin what the pipelines run on. Some add-ons (liana, via plotnine) still cap pandas below 3 and would
  # otherwise silently downgrade a working environment; with these constraints pip refuses that package
  # instead, and only the analysis that needs it is lost.
  CONS="$HOME_DIR/.core-constraints.txt"
  "$VENV/bin/pip" freeze 2>/dev/null \
    | grep -iE '^(numpy|pandas|scipy|scanpy|anndata|scikit-learn|scikit-image|matplotlib|seaborn|pydeseq2|harmonypy|leidenalg)==' >"$CONS"
  opt_ok=0; opt_missing=""
  while IFS= read -r line; do
    line="${line%%#*}"; line="$(echo "$line" | xargs)"      # strip inline comment and surrounding space
    [ -n "$line" ] || continue
    name="$(echo "$line" | sed -E 's/[<>=!~[].*//')"
    if "$VENV/bin/pip" install -c "$CONS" "$line" >>"$LOG" 2>&1; then
      opt_ok=$((opt_ok + 1))
    else
      opt_missing="$opt_missing $name"
      log "WARN: $name could not be installed without changing the core packages — skipped."
    fi
  done <"$OPT_REQ"
  if [ -z "$opt_missing" ]; then
    echo "$OPT_SHA" >"$VENV/.optional.sha"
    log "Expert add-on packages installed."
  elif [ "$opt_ok" -gt 0 ]; then
    # some installed, the rest genuinely conflict — record it so every launch does not retry a
    # resolution that cannot succeed; the analyses involved report themselves as skipped
    echo "$OPT_SHA" >"$VENV/.optional.sha"
    log "Expert add-ons installed except:$opt_missing — those analyses will report themselves as skipped."
  else
    # nothing installed at all: most likely offline, so leave it unrecorded and try again next launch
    log "WARN: no expert add-on packages could be installed (offline?) — will retry on the next launch."
  fi
fi

# ---- self-test: the server code must import cleanly with these packages
cd "$APP_DIR" || fail "App folder missing: $APP_DIR"
if ! "$VENV/bin/python" -c "import server.app" >>"$LOG" 2>&1; then
  fail "The app failed its start-up self-test (a package is incompatible). The log shows which one."
fi

# ---- optional: self-test instead of starting (Run self-test.command)
if [ "${1:-}" = "--selftest" ]; then
  echo ">> Running the self-test (about 2 minutes)…"
  "$VENV/bin/python" -m server.selftest 2>&1 | grep -v "Warning" | tee -a "$LOG"
  echo; read -r -p "Press Enter to close."
  exit 0
fi

# ---- start the server
# The server stops itself when the window that is its user interface goes away, and when this
# launcher is gone (see server/lifecycle.py). Quitting the app from the Dock kills this process
# with a signal no shell trap can catch, so the server watches the pid instead of being told.
log "Starting server on port $PORT"
export RB_LAUNCHER_PID=$$
if [ "$MODE" = terminal ]; then
  echo ">> Starting http://localhost:$PORT  (leave this window open; press Ctrl+C to stop)"
  ( for _ in $(seq 1 60); do curl -s -m 1 "http://localhost:$PORT/api/settings" >/dev/null 2>&1 && { open "http://localhost:$PORT"; exit 0; }; sleep 1; done ) &
  "$VENV/bin/python" -m uvicorn server.app:app --port "$PORT" 2>&1 | tee -a "$LOG"
  # stop here when the server stops. ("exec" inside a pipeline does not replace this script, so without this exit it fell
  # through into the GUI part below and started the server a second time after you quit.)
  exit "${PIPESTATUS[0]}"
fi

# GUI mode: this launcher stays alive for as long as the server does, so RNAseq Bench is a real app
# in the Dock — quit it there and the server goes with it. Closing the browser window stops it too;
# the sidebar's "Quit RNAseq Bench" and "Stop RNAseq Bench.command" remain as ways to stop it by hand.
"$VENV/bin/python" -m uvicorn server.app:app --port "$PORT" >>"$LOG" 2>&1 &
SERVER=$!
trap 'kill "$SERVER" 2>/dev/null' EXIT INT TERM
for _ in $(seq 1 90); do
  curl -s -m 1 "http://localhost:$PORT/api/settings" >/dev/null 2>&1 && break
  kill -0 "$SERVER" 2>/dev/null || break
  sleep 1
done
if ! curl -s -m 2 "http://localhost:$PORT/api/settings" >/dev/null 2>&1; then
  fail "The server did not start. The last lines of the log say why."
fi
open "http://localhost:$PORT"
note "Running at http://localhost:$PORT"
wait "$SERVER"
log "Server stopped — RNAseq Bench has quit."
exit 0
