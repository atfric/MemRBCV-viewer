#!/bin/sh
# Build bin/linux/MemRBCV-x86_64.AppImage from the Linux binary bin/linux/memrbcv-view (old-glibc build, see
# build-linux-oldglibc.sh): an AppDir with AppRun, desktop entry, icons and the MIME types, packed by appimagetool.
#
# Needs in tools/appimage/ (download them in a browser if this machine cannot reach GitHub's download server):
#   appimagetool-x86_64.AppImage  https://github.com/AppImage/appimagetool/releases/download/continuous/appimagetool-x86_64.AppImage
#   runtime-x86_64                https://github.com/AppImage/type2-runtime/releases/download/continuous/runtime-x86_64
# Works without FUSE (appimagetool runs with --appimage-extract-and-run).
#
# usage: sh tools/build-appimage.sh            (from the source folder or anywhere)
set -eu
HERE="$(cd "$(dirname "$0")" && pwd)"
ROOT="$(cd "$HERE/../.." && pwd)"
TOOL="$HERE/appimage/appimagetool-x86_64.AppImage"
RUNTIME="$HERE/appimage/runtime-x86_64"
BIN="$ROOT/bin/linux/memrbcv-view"
OUT="$ROOT/bin/linux/MemRBCV-x86_64.AppImage"
VERSION="$(sed -n 's/^version *= *"\(.*\)"/\1/p' "$ROOT/source/Cargo.toml" | head -1)"
for f in "$TOOL" "$RUNTIME" "$BIN"; do
  [ -f "$f" ] || { echo "missing: $f" >&2; exit 1; }
done

WORK="$(mktemp -d)"
trap 'rm -rf "$WORK"' EXIT
APPDIR="$WORK/MemRBCV.AppDir"
mkdir -p "$APPDIR/usr/bin" "$APPDIR/usr/share/applications" "$APPDIR/usr/share/mime/packages" "$APPDIR/usr/share/metainfo"
install -m755 "$BIN" "$APPDIR/usr/bin/memrbcv-view"
for s in 16 24 32 48 64 128 256; do
  install -Dm644 "$ROOT/linux/icons/memrbcv-$s.png" "$APPDIR/usr/share/icons/hicolor/${s}x${s}/apps/memrbcv.png"
done
install -m644 "$ROOT/linux/icons/memrbcv-256.png" "$APPDIR/memrbcv.png"
ln -s memrbcv.png "$APPDIR/.DirIcon"
install -m644 "$ROOT/linux/memrbcv-mime.xml" "$APPDIR/usr/share/mime/packages/memrbcv.xml"

cat > "$APPDIR/memrbcv-view.desktop" <<'DESK'
[Desktop Entry]
Type=Application
Name=MemRBCV viewer
GenericName=MemRBC shape viewer
Comment=View, analyse and minimise MemRBC shapes (.qs2, .qdata, .rds, .RData) in 3D
Exec=memrbcv-view %f
Icon=memrbcv
Terminal=false
Categories=Science;Education;Graphics;Viewer;
MimeType=application/x-memrbc-qs2;application/x-memrbc-qdata;application/x-r-rds;application/x-r-data;
StartupWMClass=memrbcv-view
DESK
cp "$APPDIR/memrbcv-view.desktop" "$APPDIR/usr/share/applications/"

# AppRun: the viewer with the arguments; the AppImage path is in $APPIMAGE (used by nothing else)
cat > "$APPDIR/AppRun" <<'RUN'
#!/bin/sh
HERE="$(dirname "$(readlink -f "$0")")"
exec "$HERE/usr/bin/memrbcv-view" "$@"
RUN
chmod +x "$APPDIR/AppRun"

chmod -R a+rX "$APPDIR"
rm -f "$OUT"
ARCH=x86_64 VERSION="$VERSION" "$TOOL" --appimage-extract-and-run --no-appstream --runtime-file "$RUNTIME" "$APPDIR" "$OUT"
chmod +x "$OUT"
ls -l "$OUT"
