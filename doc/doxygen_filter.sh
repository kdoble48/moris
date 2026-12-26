#!/bin/sh
# Doxygen input filter: prints a header without defect numbers (MB-001) and TODO marks. The file itself is not changed.
exec sed -E \
    -e 's/ ?\(MB-[0-9]+\)//g' \
    -e 's/, MB-[0-9]+\)/)/g' \
    -e 's/\(MB-[0-9]+: /(/g' \
    -e 's/(\*|\/\/[!\/]) +(TODO|FIXME):? */\1 /' \
    "$1"
