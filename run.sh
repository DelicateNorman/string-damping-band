#!/bin/sh
set -eu
cd "$(dirname "$0")"
for tool in algebra check roots exact controls cylinder cap_controls obstruction cover
do
    python3 -B "$tool.py"
done
