#!/usr/bin/env bash

# Install what the analysis facility image does not provide.
# Tested with the coffea-casa "Coffea 2026.04.0" image, which already has coffea,
# hist, correctionlib, xxhash and tabulate. Add further missing packages here.
source env.sh
pip install --user https://github.com/mcremone/rhalphalib/archive/master.zip
# The LCG release used at lxplus has no Rucio client (macros/list.py needs it).
if [[ $(hostname) == lxplus* ]]; then
    pip install --user rucio-clients
fi
