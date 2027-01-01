#!/bin/sh
# Sign DepthTrace.app with a Developer ID, have Apple notarize it, staple the
# ticket and check that Gatekeeper accepts a downloaded copy. Run on a Mac
# with Xcode or its command-line tools.
#
#   packaging/sign_and_notarize.sh dist/depthtrace-v2.6.0-macOS "Developer ID Application: NAME (TEAMID)" PROFILE
#
# PROFILE holds the notary credentials; create it once with
#   xcrun notarytool store-credentials PROFILE --apple-id you@example.org --team-id TEAMID
# (it asks for an app-specific password from account.apple.com).
set -e
TOP=${1%/}; ID=$2; PROFILE=$3
APP="$TOP/DepthTrace.app"
if [ -z "$PROFILE" ] || [ ! -d "$APP" ]; then sed -n '2,12p' "$0"; exit 2; fi

echo "== sign"
codesign --force --options runtime --timestamp --sign "$ID" "$APP"
codesign --verify --strict --all-architectures --verbose=2 "$APP"

echo "== notarize"
TMP=$(mktemp -d)
trap 'rm -rf "$TMP"' EXIT
ditto -c -k --keepParent "$APP" "$TMP/app.zip"
xcrun notarytool submit "$TMP/app.zip" --keychain-profile "$PROFILE" --wait
xcrun stapler staple "$APP"
xcrun stapler validate "$APP"

echo "== package"
rm -f "$TOP.zip"
ditto -c -k --keepParent "$TOP" "$TOP.zip"

echo "== as a user would get it: unpacked, with the quarantine mark"
mkdir "$TMP/dl"
ditto -x -k "$TOP.zip" "$TMP/dl"
GOT="$TMP/dl/$(basename "$TOP")/DepthTrace.app"
xattr -w com.apple.quarantine "0081;00000000;Safari;" "$GOT"
spctl --assess --type execute --verbose=4 "$GOT"
"$GOT/Contents/MacOS/depthtrace" version
"$GOT/Contents/MacOS/depthtrace" selftest
echo "ready: $TOP.zip"
