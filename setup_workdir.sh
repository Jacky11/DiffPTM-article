#!/bin/bash
# Gathers the scripts of this repository in <work>/scripts and copies data/ to <work>/data: the scripts are run from
# <work>, read scripts/... and data/..., and write results/ and figures/ there.
# Usage, from the root of the repository: bash setup_workdir.sh [work folder, default work]
set -e
W=${1:-work}; mkdir -p "$W/scripts" "$W/results" "$W/figures"
for d in simulations real_data tables figures figures/interface_example supplement two_variances; do
  find "$d" -maxdepth 1 -type f \( -name '*.R' -o -name '*.py' -o -name '*.sh' \) -exec cp {} "$W/scripts/" \;
done
cp -r data "$W/"
echo "$(ls "$W/scripts" | wc -l) scripts in $W/scripts"
