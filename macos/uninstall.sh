#!/bin/bash
# Remove "MemRBCV Viewer.app" and the memrbcv-view command installed by install.sh.
set -uo pipefail
for d in /Applications "$HOME/Applications"; do
  if [ -d "$d/MemRBCV Viewer.app" ]; then
    LSREG=/System/Library/Frameworks/CoreServices.framework/Frameworks/LaunchServices.framework/Support/lsregister
    [ -x "$LSREG" ] && "$LSREG" -u "$d/MemRBCV Viewer.app" || true
    rm -rf "$d/MemRBCV Viewer.app" && echo "removed $d/MemRBCV Viewer.app"
  fi
done
for b in /usr/local/bin/memrbcv-view "$HOME/bin/memrbcv-view"; do
  [ -L "$b" ] && rm -f "$b" && echo "removed $b"
done
exit 0
