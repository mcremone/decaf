#!/usr/bin/env bash
# Download a CMS golden JSON from the DQM certification area into analysis/data/jsons.
#
# Usage:
#   macros/get_golden_json.sh                 # asks for the year
#   macros/get_golden_json.sh 2024            # lists the golden JSONs of 2024, asks which one
#   macros/get_golden_json.sh 2024 <file>     # downloads that file, no questions
#
# Supported years: 2016, 2017, 2018 (legacy certification) and 2022 onwards.
# Several golden JSONs can exist for one year (per era, partial, superseded).
# Which one to use is given by the PdmV analysis pages:
#   https://twiki.cern.ch/twiki/bin/view/CMS/PdmVRun3Analysis
# Can be run from any directory.
set -euo pipefail

base=https://cms-service-dqmdc.web.cern.ch/CAF/certification
outdir="$(cd "$(dirname "${BASH_SOURCE[0]}")/../data/jsons" && pwd)"

year="${1:-}"
file="${2:-}"

if [ -z "$year" ]; then
    read -r -p "Year (2016, 2017, 2018, 2022, ...): " year
fi
if ! [[ "$year" =~ ^20[0-9][0-9]$ ]]; then
    echo "Year must have four digits, e.g. 2024. Got: '$year'" >&2
    exit 1
fi
yy="${year:2:2}"

case "$year" in
    2016|2017|2018)
        dir="Collisions$yy/13TeV/Legacy_$year"
        pattern='^Cert_.*JSON\.txt$'
        ;;
    2019|2020|2021)
        echo "No proton-proton physics data in $year." >&2
        exit 1
        ;;
    *)
        dir="Collisions$yy"
        pattern="^Cert_Collisions${year}_.*[Gg]olden.*\.json$"
        ;;
esac

if [ -z "$file" ]; then
    if ! listing="$(curl -fsSL "$base/$dir/")"; then
        echo "Could not read $base/$dir/" >&2
        exit 1
    fi
    mapfile -t files < <(printf '%s\n' "$listing" | grep -o 'href="[^"]*"' | sed 's/^href="//; s/"$//' \
                         | grep -E "$pattern" | grep -v -i 'muon' | sort -u)
    if [ "${#files[@]}" -eq 0 ]; then
        echo "No golden JSON found in $base/$dir/" >&2
        exit 1
    elif [ "${#files[@]}" -eq 1 ]; then
        file="${files[0]}"
    else
        echo "Golden JSONs available for $year:"
        for i in "${!files[@]}"; do
            printf '  %2d) %s\n' "$((i + 1))" "${files[$i]}"
        done
        read -r -p "Which one? [1-${#files[@]}]: " n
        if ! [[ "$n" =~ ^[0-9]+$ ]] || [ "$n" -lt 1 ] || [ "$n" -gt "${#files[@]}" ]; then
            echo "Not a valid choice: '$n'" >&2
            exit 1
        fi
        file="${files[$((n - 1))]}"
    fi
fi

if [[ "$file" == */* ]]; then
    echo "Give a file name, not a path: '$file'" >&2
    exit 1
fi

tmp="$(mktemp)"
trap 'rm -f "$tmp"' EXIT
if ! curl -fsSL -o "$tmp" "$base/$dir/$file"; then
    echo "Could not download $base/$dir/$file" >&2
    exit 1
fi

# Check that it is a lumi mask before it replaces anything, and print what it holds.
python3 - "$tmp" <<'EOF'
import json, sys
d = json.load(open(sys.argv[1]))
n = sum(b - a + 1 for ranges in d.values() for a, b in ranges)
print(f"{len(d)} runs, {n} lumi sections, runs {min(d, key=int)} to {max(d, key=int)}")
EOF

mv "$tmp" "$outdir/$file"
chmod 644 "$outdir/$file"
trap - EXIT
echo "Saved $outdir/$file"
