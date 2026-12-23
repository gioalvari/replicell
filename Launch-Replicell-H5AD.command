#!/bin/zsh
# Ask for one local .h5ad folder, then start Launch-Replicell.command with it.
# Cancelling the dialog exits without starting anything. Loopback only.
emulate -L zsh
setopt no_unset pipe_fail

HERE=${0:A:h}
OSASCRIPT=${REPLICELL_OSASCRIPT:-/usr/bin/osascript}
# Fixed script text; no user data is interpolated into AppleScript.
DIR=$("$OSASCRIPT" -e 'POSIX path of (choose folder with prompt "Choose the folder with .h5ad files")' 2>/dev/null) || {
  print "No folder chosen; Replicell not started."
  exit 0
}
DIR=${DIR%$'\n'}
if [[ -z $DIR ]]; then
  print "No folder chosen; Replicell not started."
  exit 0
fi
exec "$HERE/Launch-Replicell.command" "$DIR"
