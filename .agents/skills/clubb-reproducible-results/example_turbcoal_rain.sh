#!/bin/bash
# Example reproduction script: how much does P3 turbulent coalescence
# (l_p3_turbcoal) increase the RICO surface rain?
#
# Runs rico_silhs with P3 without and with turbulent coalescence for several
# SILHS seeds, because one seed is too noisy, then prints the mean surface
# rain rate of each run and the ratio of the seed averages.
#
# Usage, from the repository root: ./example_turbcoal_rain.sh [hours]
#   hours: simulated time (default 24)

set -euxo pipefail

hours=${1:-24}
seeds="1 2 3 4 5 6"
out_dir=$PWD/output/example_turbcoal_rain

# 1. Compile
python3 compile.py

# 2. Run without and with turbulent coalescence for each seed
p3_settings='
    "model_setting.time_final": '$((hours * 3600))'.0,
    "microphysics_setting.microphys_scheme": "p3",
    "microphysics_setting.l_ice_microphys": true,
    "microphysics_setting.l_cloud_sed": false,
    "microphysics_setting.lh_microphys_type": "interactive",
    "microphysics_setting.p3_lookup_table_dir": "/home/pub/p3_microphys_input_table"'

for seed in $seeds; do
  for turbcoal in false true; do
    run_scripts/run_scm.py rico_silhs -override "{ $p3_settings,
        \"microphysics_setting.lh_seed\": $seed,
        \"microphysics_setting.l_p3_turbcoal\": $turbcoal }" \
      -output_dir $out_dir/seed${seed}_turbcoal_$turbcoal
  done
done

# 3. Compare the mean surface rain rate
set +x
python3 $(dirname "$0")/example_turbcoal_rain.py $out_dir $seeds
