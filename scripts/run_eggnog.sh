#!/usr/bin/env bash
set -euo pipefail
: "${1:?public protein FASTA}" "${2:?eggNOG database directory}" "${3:?output directory}"
mkdir -p "$3"
emapper.py -i "$1" --itype proteins -m diamond --data_dir "$2" --cpu "${THREADS:-4}" -o control --output_dir "$3"
