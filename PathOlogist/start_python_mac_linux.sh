#!/bin/sh
# Starts PathOlogist on macOS and Linux:  sh start_python_mac_linux.sh
# The first start prepares a Python environment in the folder python/venv.
cd "$(dirname "$0")/python" 2>/dev/null || cd "$(dirname "$0")" || exit 1
PY=venv/bin/python

if [ ! -f pathologist/__main__.py ]; then
    echo "The folder \"python\" was not found. Unzip the package completely and keep this file in it."
    exit 1
fi

# an environment that was not completed, or whose Python was removed, is made again
if ! "$PY" -m pip --version >/dev/null 2>&1; then
    FOUND=
    for P in "$PYTHON" python3 python3.15 python3.14 python3.13 python3.12 python3.11 python3.10; do
        if [ -n "$P" ] && "$P" -c 'import sys; sys.exit(sys.version_info < (3, 10))' 2>/dev/null; then
            FOUND=$P
            break
        fi
    done
    if [ -z "$FOUND" ]; then
        echo "Python 3.10 or later was not found."
        echo "macOS: install it from https://www.python.org/downloads/macos/"
        echo "Linux: install it with the package manager, for example: sudo apt install python3 python3-venv"
        echo "Then start this file again."
        exit 1
    fi
    echo "First start: preparing Python. This takes a few minutes and needs the internet."
    if ! "$FOUND" -m venv --clear venv; then
        rm -rf venv
        echo "The Python environment could not be made."
        echo "Ubuntu and Debian need one more package: sudo apt install python3-venv"
        echo "Then start this file again."
        exit 1
    fi
fi

if ! "$PY" -c "import numpy, scipy, matplotlib, PySide6" >/dev/null 2>&1; then
    if ! "$PY" -m pip install -r requirements.txt; then
        echo "The Python packages could not be installed. Check the internet connection and start this file again."
        exit 1
    fi
fi

"$PY" -m pathologist "$@"
STATUS=$?
if [ $STATUS -ne 0 ] && [ $# -eq 0 ] && [ "$(uname)" = Linux ]; then
    echo
    echo "The window did not open or was closed by an error. On Linux, system packages may be missing:"
    echo "  Ubuntu, Debian: sudo apt install libxcb-cursor0 libegl1 libxkbcommon-x11-0"
    echo "  Fedora:         sudo dnf install xcb-util-cursor mesa-libEGL libxkbcommon-x11"
fi
exit $STATUS
