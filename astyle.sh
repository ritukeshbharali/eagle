#!/bin/sh
# Format C++ sources in the Jem/Jive indentation style.
# Usage: ./astyle.sh [files...]   (default: all sources)

set -e
cd "$(dirname "$0")"

if [ $# -eq 0 ]; then
  set -- $(find src include tests demo \
             \( -name '*.cpp' -o -name '*.h' -o -name '*.t' \))
fi

astyle --options=astyle.rc -q "$@"
python3 scripts/formatting/fixhang.py "$@"
