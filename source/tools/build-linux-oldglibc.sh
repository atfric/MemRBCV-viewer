#!/bin/sh
# Linux binary that runs on glibc >= 2.25 (e.g. RHEL/Rocky 8 clusters with glibc 2.28), built on a newer system:
# linked against the C library of Ubuntu 18.04 (glibc 2.27) instead of the build machine's.
# Usage: sh tools/build-linux-oldglibc.sh   (from source/; needs curl, dpkg-deb, gcc, cargo)
set -e
SYS=${SYS:-/tmp/oldsys}
mkdir -p "$SYS" && cd "$SYS"
for p in pool/main/g/glibc/libc6_2.27-3ubuntu1.6_amd64.deb pool/main/g/glibc/libc6-dev_2.27-3ubuntu1.6_amd64.deb \
         pool/main/l/linux/linux-libc-dev_4.15.0-213.224_amd64.deb "pool/main/g/gcc-8/libgcc1_8.4.0-1ubuntu1~18.04_amd64.deb"; do
  [ -f "$(basename "$p")" ] || curl -sf -O "http://archive.ubuntu.com/ubuntu/$p"
done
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
