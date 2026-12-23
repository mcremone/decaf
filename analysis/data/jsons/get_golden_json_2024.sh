#!/usr/bin/env bash
# Fetch the 2024 Golden JSON listed on the PdmV Run 3 analysis page.
# Run from analysis/data/jsons.
set -euo pipefail
f=Cert_Collisions2024_378981_386951_Golden.json
curl -fsSL -o "$f" "https://cms-service-dqmdc.web.cern.ch/CAF/certification/Collisions24/$f"
python3 -c "import json,sys; d=json.load(open('$f')); print(len(d),'runs,',sum(b-a+1 for r in d.values() for a,b in r),'lumi sections, runs',min(d),'to',max(d))"
