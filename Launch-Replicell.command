#!/bin/zsh
# Launch the local Replicell workbench (post-setup). Loopback only.
# REPLICELL_NO_BROWSER=1 skips opening the browser (headless smoke test).
emulate -L zsh
setopt no_unset pipe_fail

cd -- "${0:A:h}" || { print -u2 "Cannot enter the checkout directory."; exit 1; }

PY=.venv/bin/python
if [[ ! -x $PY ]]; then
  print -u2 "Missing $PY. Run setup first: uv sync --frozen (see docs/workbench.md)."
  exit 1
fi
if [[ ! -f workbench/dist/index.html ]]; then
  print -u2 "Missing workbench/dist/index.html. Build first: cd workbench && npm ci && npm run build."
  exit 1
fi

# Optional .h5ad folder: one dropped/passed folder, else $REPLICELL_H5AD_DIR.
if (( $# > 1 )); then
  print -u2 "Pass at most one .h5ad folder."
  exit 2
fi
H5AD_DIR=${1:-${REPLICELL_H5AD_DIR:-}}
H5AD_ARGS=()
if [[ -n $H5AD_DIR ]]; then
  if [[ -L $H5AD_DIR || ! -d $H5AD_DIR ]]; then
    print -u2 "Not a real folder (symlinks are refused): $H5AD_DIR"
    exit 2
  fi
  H5AD_ARGS=(--h5ad-dir "${H5AD_DIR:A}")
  print "Session .h5ad folder: ${H5AD_DIR:A}"
fi

port_free() {
  $PY -c 'import socket,sys
s=socket.socket()
try:
    s.bind(("127.0.0.1", int(sys.argv[1])))
except OSError:
    sys.exit(1)
finally:
    s.close()' "$1"
}

PORT=""
for p in {8765..8775}; do
  if port_free $p; then PORT=$p; break; fi
done
if [[ -z $PORT ]]; then
  print -u2 "Ports 8765-8775 on 127.0.0.1 are all busy. Stop one and retry."
  exit 1
fi

CHILD=""
cleanup() {
  if [[ -n $CHILD ]] && kill -0 $CHILD 2>/dev/null; then
    kill -TERM $CHILD 2>/dev/null
    wait $CHILD 2>/dev/null
  fi
  CHILD=""
}
trap cleanup EXIT
trap 'cleanup; exit 130' INT
trap 'cleanup; exit 143' TERM HUP

URL="http://127.0.0.1:$PORT"
print "Starting Replicell workbench on $URL (Ctrl-C to stop)..."
$PY -m replicell.workbench --port $PORT "${H5AD_ARGS[@]}" &
CHILD=$!

ready=0
for i in {1..90}; do
  if ! kill -0 $CHILD 2>/dev/null; then
    print -u2 "Workbench exited during startup; see messages above."
    CHILD=""
    exit 1
  fi
  if curl -fsS --noproxy '*' --max-time 2 "$URL/api/status" >/dev/null 2>&1; then
    ready=1; break
  fi
  sleep 0.5
done
if (( ! ready )); then
  print -u2 "Workbench did not become ready within 45 s."
  exit 1
fi

print "Ready: $URL"
if [[ ${REPLICELL_NO_BROWSER:-} != 1 ]]; then
  open "$URL/"
fi

wait $CHILD
rc=$?
CHILD=""
exit $rc
