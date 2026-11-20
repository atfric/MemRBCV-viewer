#!/bin/bash
# Build "MemRBCV Viewer.app" on a Mac (macOS 11 or newer, Apple Silicon or Intel).
#
# Needs: the Xcode command line tools (xcode-select --install) and Rust (https://rustup.rs).
# Result: macos/build/MemRBCV Viewer.app (universal binary arm64 + x86_64 when both targets build), and
#         macos/build/memrbcv-view (the command-line program, same binary).
#
# The .app is a small AppleScript applet that receives the files opened in Finder (double click, drag onto the
# icon, "Open With") and starts the viewer program inside the bundle with them; several files at once become one
# chain, as on the command line. Document types: .qs2, .qdata, .rds, .RData, .rda.
set -euo pipefail

HERE="$(cd "$(dirname "$0")" && pwd)"
ROOT="$(cd "$HERE/.." && pwd)"
SRC="$ROOT/source"
OUT="$HERE/build"
APP="$OUT/MemRBCV Viewer.app"
ICON_PNG="$ROOT/source/viewer/res/memrbcv.png"

command -v cargo >/dev/null || { echo "Rust is missing: install it from https://rustup.rs"; exit 1; }
command -v osacompile >/dev/null || { echo "osacompile missing (this script runs on macOS only)"; exit 1; }
mkdir -p "$OUT"

# 1. binaries (universal when both Apple targets are available)
targets=()
for t in aarch64-apple-darwin x86_64-apple-darwin; do
  if command -v rustup >/dev/null; then rustup target add "$t" >/dev/null 2>&1 || true; fi
  if (cd "$SRC" && cargo build --release -p memrbcv-view --target "$t"); then
    targets+=("$SRC/target/$t/release/memrbcv-view")
  else
    echo "note: build for $t failed, continuing without it"
  fi
done
if [ ${#targets[@]} -eq 0 ]; then
  (cd "$SRC" && cargo build --release -p memrbcv-view)
  targets=("$SRC/target/release/memrbcv-view")
fi
if [ ${#targets[@]} -gt 1 ]; then
  lipo -create "${targets[@]}" -output "$OUT/memrbcv-view"
else
  cp "${targets[0]}" "$OUT/memrbcv-view"
fi
chmod +x "$OUT/memrbcv-view"
echo "binary: $OUT/memrbcv-view ($(lipo -archs "$OUT/memrbcv-view" 2>/dev/null || echo host))"

# 2. the applet: forwards opened files to the viewer program
rm -rf "$APP"
cat > "$OUT/launcher.applescript" <<'EOS'
on run
	do shell script quoted form of (POSIX path of (path to me)) & "Contents/Resources/memrbcv-view >> " & quoted form of (POSIX path of (path to library folder from user domain)) & "Logs/MemRBCV-viewer.log 2>&1 &"
end run
on open theFiles
	set args to ""
	repeat with f in theFiles
		set args to args & " " & quoted form of (POSIX path of f)
	end repeat
	do shell script quoted form of (POSIX path of (path to me)) & "Contents/Resources/memrbcv-view" & args & " >> " & quoted form of (POSIX path of (path to library folder from user domain)) & "Logs/MemRBCV-viewer.log 2>&1 &"
end open
EOS
osacompile -o "$APP" "$OUT/launcher.applescript"
cp "$OUT/memrbcv-view" "$APP/Contents/Resources/memrbcv-view"

# 3. icon (.icns from the PNG of the Windows / Linux icon)
ICONSET="$OUT/memrbcv.iconset"
rm -rf "$ICONSET"; mkdir -p "$ICONSET"
for s in 16 32 64 128 256 512; do
  sips -z $s $s "$ICON_PNG" --out "$ICONSET/icon_${s}x${s}.png" >/dev/null
  d=$((s * 2))
  sips -z $d $d "$ICON_PNG" --out "$ICONSET/icon_${s}x${s}@2x.png" >/dev/null
done
iconutil -c icns "$ICONSET" -o "$APP/Contents/Resources/applet.icns"
cp "$APP/Contents/Resources/applet.icns" "$APP/Contents/Resources/memrbcv-doc.icns"

# 4. Info.plist: name, identifier, document types
PB=/usr/libexec/PlistBuddy
PL="$APP/Contents/Info.plist"
$PB -c "Set :CFBundleName MemRBCV Viewer" "$PL" 2>/dev/null || $PB -c "Add :CFBundleName string MemRBCV Viewer" "$PL"
$PB -c "Add :CFBundleIdentifier string de.awi.memrbcv-viewer" "$PL" 2>/dev/null || $PB -c "Set :CFBundleIdentifier de.awi.memrbcv-viewer" "$PL"
$PB -c "Add :CFBundleShortVersionString string 0.1.0" "$PL" 2>/dev/null || true
$PB -c "Delete :CFBundleDocumentTypes" "$PL" 2>/dev/null || true
$PB -c "Add :CFBundleDocumentTypes array" "$PL"
i=0
for spec in "qs2:MemRBC shape file (qs2):Owner" "qdata:MemRBC shape file (qdata):Owner" "rds:R data file (rds):Alternate" "RData:R workspace (RData):Alternate" "rda:R workspace (rda):Alternate"; do
  ext="${spec%%:*}"; rest="${spec#*:}"; name="${rest%%:*}"; rank="${rest##*:}"
  $PB -c "Add :CFBundleDocumentTypes:$i dict" "$PL"
  $PB -c "Add :CFBundleDocumentTypes:$i:CFBundleTypeName string $name" "$PL"
  $PB -c "Add :CFBundleDocumentTypes:$i:CFBundleTypeRole string Viewer" "$PL"
  $PB -c "Add :CFBundleDocumentTypes:$i:LSHandlerRank string $rank" "$PL"
  $PB -c "Add :CFBundleDocumentTypes:$i:CFBundleTypeIconFile string memrbcv-doc" "$PL"
  $PB -c "Add :CFBundleDocumentTypes:$i:CFBundleTypeExtensions array" "$PL"
  $PB -c "Add :CFBundleDocumentTypes:$i:CFBundleTypeExtensions:0 string $ext" "$PL"
  i=$((i + 1))
done

# 5. ad-hoc signature (required for arm64; no Apple developer ID needed for local use)
codesign --force --deep --sign - "$APP" >/dev/null 2>&1 || echo "note: codesign failed (the app still runs after: xattr -dr com.apple.quarantine \"$APP\")"
rm -rf "$ICONSET" "$OUT/launcher.applescript"
echo "app:    $APP"
echo "install: bash \"$HERE/install.sh\""
