#!/bin/sh
# Linux binary that runs on glibc >= 2.25 (e.g. RHEL/Rocky 8 clusters with glibc 2.28), built on a newer system:
# linked against the C library of Ubuntu 18.04 (glibc 2.27) instead of the build machine's.
# Usage: sh tools/build-linux-oldglibc.sh   (from source/; needs curl, sha256sum, dpkg-deb, gcc, cargo)
set -e
SYS=${SYS:-/tmp/oldsys}
mkdir -p "$SYS" && cd "$SYS"
# the packages and their SHA-256 (pinned: a download that differs is refused, whatever the transport did)
while read -r sum p; do
  f=$(basename "$p")
  [ -f "$f" ] || curl -sf --retry 3 -o "$f" "https://archive.ubuntu.com/ubuntu/$p" || curl -sf --retry 3 -o "$f" "http://archive.ubuntu.com/ubuntu/$p"
  echo "$sum  $f" | sha256sum -c --quiet - || { echo "checksum mismatch: $f (removed)"; rm -f "$f"; exit 1; }
done <<'PINS'
5b813d4512491cd8fb30b2eb9192349ee75ffe3c9f21ae136cc7b2429f70c3b2 pool/main/g/glibc/libc6_2.27-3ubuntu1.6_amd64.deb
96ae7d2cf38f0547ca3cccb3344c8802fdf5bcd71c4b6d9aed09558ac8cc87db pool/main/g/glibc/libc6-dev_2.27-3ubuntu1.6_amd64.deb
06d9f16644d3a1b2ab7dd01730e833d516b6f575d975855f496eea6463fef2f6 pool/main/l/linux/linux-libc-dev_4.15.0-213.224_amd64.deb
116dadf4ceaba7150eb46a6598dd3defa62b1b2a6578fb494f4c932878634994 pool/main/g/gcc-8/libgcc1_8.4.0-1ubuntu1~18.04_amd64.deb
PINS
rm -rf root
for f in *.deb; do dpkg-deb -x "$f" root; done
# absolute symlinks of the dev files (libdl.so -> /lib/...) must point into the old system, not the build machine
find root -type l | while read -r l; do t=$(readlink "$l"); case "$t" in /*) ln -sf "$SYS/root$t" "$l";; esac; done
mkdir -p linkdir && ln -sf "$SYS/root/lib/x86_64-linux-gnu/libgcc_s.so.1" linkdir/libgcc_s.so
cd - >/dev/null
# libdl / libpthread / librt are separate libraries before glibc 2.34; build scripts keep the host libraries
CARGO_TARGET_X86_64_UNKNOWN_LINUX_GNU_RUSTFLAGS="-C link-arg=--sysroot=$SYS/root -C link-arg=-L$SYS/linkdir \
 -C link-arg=-L$SYS/root/usr/lib/x86_64-linux-gnu -C link-arg=-L$SYS/root/lib/x86_64-linux-gnu \
 -C link-arg=-Wl,--no-as-needed,-ldl,-lpthread,-lrt" \
  cargo build --release --target x86_64-unknown-linux-gnu -p memrbcv-view
B=${CARGO_TARGET_DIR:-target}/x86_64-unknown-linux-gnu/release/memrbcv-view
echo "highest glibc symbol version needed:"; objdump -T "$B" | grep -o 'GLIBC_[0-9.]*' | sort -t. -k2,2n -k3,3n -u | tail -1
