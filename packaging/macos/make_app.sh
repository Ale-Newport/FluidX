#!/bin/sh
# Assembles FluidX.app from a release build and zips it for distribution.
#   packaging/macos/make_app.sh [build-dir] [out-dir]     (run from the repository root)
# The bundle holds the lab, the command-line runner, the scenes and the prefabs. It is ad-hoc signed,
# which Apple Silicon requires to run it; it is not notarized (see docs/INSTALL.md).
set -eu
BUILD=${1:-build/release}
OUT=${2:-dist}
test -x "$BUILD/fluidx-lab" || { echo "no $BUILD/fluidx-lab: build with -DFLUIDX_BUILD_APP=ON first" >&2; exit 1; }
VERSION=$(sed -n 's/^project(FluidX VERSION \([0-9.]*\).*/\1/p' CMakeLists.txt)
APP="$OUT/FluidX.app"
rm -rf "$APP"
mkdir -p "$APP/Contents/MacOS" "$APP/Contents/Resources"
cp "$BUILD/fluidx-lab" "$APP/Contents/MacOS/FluidX"
cp "$BUILD/fluidx" "$APP/Contents/MacOS/fluidx-cli"  # not "fluidx": macOS file names ignore case
cp -R scenes prefabs "$APP/Contents/Resources/"
sed "s/@VERSION@/$VERSION/g" packaging/macos/Info.plist.in > "$APP/Contents/Info.plist"

ICONSET=$(mktemp -d)/FluidX.iconset
mkdir -p "$ICONSET"
for s in 16 32 128 256 512; do
  sips -z $s $s packaging/macos/icon.png --out "$ICONSET/icon_${s}x${s}.png" >/dev/null
  sips -z $((s * 2)) $((s * 2)) packaging/macos/icon.png --out "$ICONSET/icon_${s}x${s}@2x.png" >/dev/null
done
iconutil -c icns "$ICONSET" -o "$APP/Contents/Resources/FluidX.icns"
rm -rf "$(dirname "$ICONSET")"

codesign --force --deep --sign - "$APP"
(cd "$OUT" && ditto -c -k --keepParent FluidX.app "FluidX-$VERSION-macos-arm64.zip")
echo "$OUT/FluidX.app and $OUT/FluidX-$VERSION-macos-arm64.zip"
