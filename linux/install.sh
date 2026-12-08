#!/usr/bin/env bash
# MemRBCV viewer -- Ubuntu / Linux installer
#
#   ./install.sh            per user (~/.local), no sudo needed
#   ./install.sh --system   for all users (/usr/local, asks for sudo); also needed for thumbnails in GNOME Files
#                           (Nautilus runs thumbnailers in a sandbox that only sees /usr)
#
# Installs: the viewer memrbcv-view, the file types .qs2 / .qdata (icon, opens in the viewer on double click),
# .rds / .RData / .rda ("Open With" MemRBCV viewer), shape thumbnails for file managers, a menu entry with icon
# (also in the GNOME dash / Alt+Tab: the window has WM_CLASS memrbcv-view) and a desktop icon "MemRBCV viewer".
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(dirname "$HERE")"
SRC_BIN="$ROOT/bin/linux/memrbcv-view"

MODE=user
[ "${1:-}" = "--system" ] && MODE=system
if [ "$MODE" = system ]; then
  PREFIX=/usr/local
  if [ "$(id -u)" -ne 0 ]; then SUDO=sudo; else SUDO=; fi
else
  PREFIX="$HOME/.local"
  SUDO=
fi

[ -f "$SRC_BIN" ] || { echo "error: $SRC_BIN not found"; exit 1; }
echo "MemRBCV viewer setup ($MODE install to $PREFIX)"

# remove an earlier installation of the other kind? only warn
if [ "$MODE" = user ] && [ -x /usr/local/bin/memrbcv-view ]; then echo "note: a system installation exists in /usr/local as well"; fi

BIN="$PREFIX/bin/memrbcv-view"
$SUDO install -Dm755 "$SRC_BIN" "$BIN"

# icons (application and file type)
for s in 16 24 32 48 64 128 256; do
  $SUDO install -Dm644 "$HERE/icons/memrbcv-$s.png" "$PREFIX/share/icons/hicolor/${s}x${s}/apps/memrbcv.png"
  $SUDO install -Dm644 "$HERE/icons/memrbcv-$s.png" "$PREFIX/share/icons/hicolor/${s}x${s}/mimetypes/application-x-memrbc-qs2.png"
done
$SUDO gtk-update-icon-cache -f -t "$PREFIX/share/icons/hicolor" >/dev/null 2>&1 || true

# MIME types .qs2 / .qdata
$SUDO install -Dm644 "$HERE/memrbcv-mime.xml" "$PREFIX/share/mime/packages/memrbcv.xml"
$SUDO update-mime-database "$PREFIX/share/mime" >/dev/null 2>&1 || echo "note: update-mime-database not found (package shared-mime-info)"

# menu entry
DESKTOP_FILE="$(mktemp)"
cat > "$DESKTOP_FILE" <<DESK
[Desktop Entry]
Type=Application
Name=MemRBCV viewer
GenericName=MemRBC shape viewer
Comment=View, analyse and minimise MemRBC shapes (.qs2, .qdata, .rds, .RData) in 3D
Exec="$BIN" %f
TryExec=$BIN
Icon=memrbcv
Terminal=false
Categories=Science;Education;Graphics;Viewer;
MimeType=application/x-memrbc-qs2;application/x-memrbc-qdata;application/x-r-rds;application/x-r-data;
StartupWMClass=memrbcv-view
DESK
$SUDO install -Dm644 "$DESKTOP_FILE" "$PREFIX/share/applications/memrbcv-view.desktop"
$SUDO update-desktop-database "$PREFIX/share/applications" >/dev/null 2>&1 || true

# thumbnails in file managers (GNOME Files / Nautilus, Nemo, Caja, Thunar via tumbler)
THUMB_FILE="$(mktemp)"
cat > "$THUMB_FILE" <<THUMB
[Thumbnailer Entry]
TryExec=$BIN
Exec=$BIN --thumb %s %o %i
MimeType=application/x-memrbc-qs2;application/x-memrbc-qdata;application/x-r-rds;application/x-r-data;
THUMB
$SUDO install -Dm644 "$THUMB_FILE" "$PREFIX/share/thumbnailers/memrbcv.thumbnailer"
rm -f "$DESKTOP_FILE" "$THUMB_FILE"
rm -rf "$HOME/.cache/thumbnails/fail" 2>/dev/null || true

# default application for .qs2 / .qdata (per user)
xdg-mime default memrbcv-view.desktop application/x-memrbc-qs2 application/x-memrbc-qdata 2>/dev/null || true

# desktop icon (a launcher, shown without arrow)
DESK_DIR="$(xdg-user-dir DESKTOP 2>/dev/null || echo "$HOME/Desktop")"
if [ -d "$DESK_DIR" ]; then
  cp "$PREFIX/share/applications/memrbcv-view.desktop" "$DESK_DIR/memrbcv-view.desktop"
  chmod +x "$DESK_DIR/memrbcv-view.desktop"
  gio set "$DESK_DIR/memrbcv-view.desktop" metadata::trusted true 2>/dev/null || true
  echo "Desktop icon: $DESK_DIR/memrbcv-view.desktop"
fi

# PATH hint for user installs
case ":$PATH:" in *":$PREFIX/bin:"*) ;; *) echo "note: $PREFIX/bin is not in PATH (log out and in, or add it) for 'memrbcv-view' in a terminal";; esac
# optional helpers
command -v zenity >/dev/null 2>&1 || echo "optional: sudo apt install zenity     (file dialog: key O, start without a file)"
command -v xclip >/dev/null 2>&1 || command -v wl-copy >/dev/null 2>&1 || echo "optional: sudo apt install xclip      (key C: copy the info to the clipboard)"
if [ "$MODE" = user ]; then
  echo "note: GNOME Files shows shape thumbnails only with a system install (./install.sh --system)"
fi
echo
echo "Done. Double-click a .qs2 file, use the menu entry 'MemRBCV viewer', or run: memrbcv-view FILE"
