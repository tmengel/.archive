#!/bin/bash
set -euo pipefail
[[ $# -eq 2 ]] || { echo "usage: $0 list1 list2" >&2; exit 1; }
comm -12 <(sort -u "$1") <(sort -u "$2")  | sort -n

