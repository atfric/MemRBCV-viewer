#!/bin/bash
# Install "MemRBCV Viewer.app" (built by build_app.sh, or downloaded from the GitHub Actions build) into
# /Applications (or ~/Applications without admin rights) and the command-line program memrbcv-view into
# /usr/local/bin (or ~/bin).
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
SRC_APP="$HERE/build/MemRBCV Viewer.app"
[ -d "$SRC_APP" ] || SRC_APP="$HERE/MemRBCV Viewer.app"
[ -d "$SRC_APP" ] || { echo "MemRBCV Viewer.app not found: run build_app.sh first"; exit 1; }

DEST=/Applications
if [ ! -w "$DEST" ]; then DEST="$HOME/Applications"; mkdir -p "$DEST"; fi
rm -rf "$DEST/MemRBCV Viewer.app"
cp -R "$SRC_APP" "$DEST/"
# downloaded copies carry the quarantine flag; the app is ad-hoc signed only
xattr -dr com.apple.quarantine "$DEST/MemRBCV Viewer.app" 2>/dev/null || true
# register the document types with Launch Services
LSREG=/System/Library/Frameworks/CoreServices.framework/Frameworks/LaunchServices.framework/Support/lsregister
[ -x "$LSREG" ] && "$LSREG" -f "$DEST/MemRBCV Viewer.app" || true

BIN=/usr/local/bin
if [ ! -w "$BIN" ]; then BIN="$HOME/bin"; mkdir -p "$BIN"; fi
ln -sf "$DEST/MemRBCV Viewer.app/Contents/Resources/memrbcv-view" "$BIN/memrbcv-view"
mkdir -p "$HOME/Library/Logs"

echo "installed: $DEST/MemRBCV Viewer.app"
echo "command:   $BIN/memrbcv-view   (add $BIN to PATH if needed)"
echo "To open .qs2 files with it by default: Finder > select a .qs2 file > Get Info > Open with > MemRBCV Viewer > Change All."
