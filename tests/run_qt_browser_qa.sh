#!/bin/sh
# Optional local QtWebEngine acceptance. Use this environment if Chromium binary is absent.
set -eu
here="$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)"
: "${SLICER_EXEC:=/opt/slicer/5.12.4/Slicer}"
export QT_QPA_PLATFORM=offscreen
export QT_QPA_PLATFORM_PLUGIN_PATH=${QT_QPA_PLATFORM_PLUGIN_PATH:-/usr/lib/x86_64-linux-gnu/qt5/plugins/platforms}
export QT_QUICK_BACKEND=software QT_OPENGL=software QTWEBENGINE_DISABLE_SANDBOX=1
export QTWEBENGINE_CHROMIUM_FLAGS='--no-sandbox --disable-gpu --disable-gpu-compositing --disable-dev-shm-usage --disable-software-rasterizer'
exec timeout 90s "$SLICER_EXEC" --no-splash --no-main-window --disable-cli-modules --disable-loadable-modules --disable-scripted-loadable-modules --python-script "$here/qt_browser_qa.py"
