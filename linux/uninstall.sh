#!/usr/bin/env bash
# MemRBCV viewer -- remove a Linux installation   (./uninstall.sh  or  ./uninstall.sh --system)
set -uo pipefail
MODE=user
[ "${1:-}" = "--system" ] && MODE=system
if [ "$MODE" = system ]; then PREFIX=/usr/local; if [ "$(id -u)" -ne 0 ]; then SUDO=sudo; else SUDO=; fi; else PREFIX="$HOME/.local"; SUDO=; fi
$SUDO rm -f "$PREFIX/bin/memrbcv-view" "$PREFIX/share/applications/memrbcv-view.desktop" "$PREFIX/share/thumbnailers/memrbcv.thumbnailer" "$PREFIX/share/mime/packages/memrbcv.xml"
for s in 16 24 32 48 64 128 256; do
  $SUDO rm -f "$PREFIX/share/icons/hicolor/${s}x${s}/apps/memrbcv.png" "$PREFIX/share/icons/hicolor/${s}x${s}/mimetypes/application-x-memrbc-qs2.png"
done
$SUDO update-mime-database "$PREFIX/share/mime" >/dev/null 2>&1 || true
$SUDO update-desktop-database "$PREFIX/share/applications" >/dev/null 2>&1 || true
$SUDO gtk-update-icon-cache -f -t "$PREFIX/share/icons/hicolor" >/dev/null 2>&1 || true
DESK_DIR="$(xdg-user-dir DESKTOP 2>/dev/null || echo "$HOME/Desktop")"
rm -f "$DESK_DIR/memrbcv-view.desktop"
echo "MemRBCV viewer removed from $PREFIX."
