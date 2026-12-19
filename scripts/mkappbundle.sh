#!/bin/sh
#Make a macOS application bundle (used by tools/Makefile.am):
#mkappbundle.sh <bundle.app> <name> <executable> <icon.icns> <bundle id> <executable name> <icon name>
set -e
if [ $# -ne 7 ];then
	echo "Usage: $0 <bundle.app> <name> <executable> <icon.icns> <bundle id> <executable name> <icon name>" >&2
	exit 1
fi
app=$1; name=$2; exe=$3; icns=$4; bundle_id=$5; exec_name=$6; icon_name=$7
mkdir -p "$app/Contents/MacOS" "$app/Contents/Resources"
cat > "$app/Contents/Info.plist" <<EOF
<?xml version="1.0" encoding="UTF-8"?>
<!DOCTYPE plist PUBLIC "-//Apple//DTD PLIST 1.0//EN"
 "http://www.apple.com/DTDs/PropertyList-1.0.dtd">
<plist version="1.0">
<dict>
    <key>CFBundleName</key>
    <string>$name</string>
    <key>CFBundleExecutable</key>
    <string>$exec_name</string>
    <key>CFBundleIdentifier</key>
    <string>$bundle_id</string>
    <key>CFBundlePackageType</key>
    <string>APPL</string>
    <key>CFBundleVersion</key>
    <string>1.0</string>
    <key>CFBundleShortVersionString</key>
    <string>1.0</string>
    <key>CFBundleIconFile</key>
    <string>$icon_name</string>
</dict>
</plist>
EOF
cp "$icns" "$app/Contents/Resources/$icon_name.icns"
cp "$exe" "$app/Contents/MacOS/$exec_name"
touch "$app"
