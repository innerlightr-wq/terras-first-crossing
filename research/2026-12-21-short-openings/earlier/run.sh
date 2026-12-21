#!/bin/sh
set -eu
cd "$(dirname "$0")"
for x in verify_staircase verify_records verify152
do
  python3 -I -B "$x.py"
done
