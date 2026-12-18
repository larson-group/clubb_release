#!/usr/bin/env python3
"""Print the rico_silhs surface rain with and without P3 turbulent coalescence.

Reads the runs written by example_turbcoal_rain.sh and prints, for each SILHS
seed, the mean surface rain rate without and with turbulent coalescence, then
the ratio of the seed averages.

Usage: python3 example_turbcoal_rain.py <output dir> <seed> [<seed> ...]
"""

import sys

import netCDF4

out_dir = sys.argv[1]
seeds = sys.argv[2:]


def mean_rain(run):
    """Mean surface rain rate of one run [mm/day]."""
    stats = netCDF4.Dataset(f"{out_dir}/{run}/rico_silhs_stats.nc")
    return stats["precip_rate_sfc"][:].mean()


print("seed   off [mm/day]   on [mm/day]   on / off")
off, on = [], []
for seed in seeds:
    off.append(mean_rain(f"seed{seed}_turbcoal_false"))
    on.append(mean_rain(f"seed{seed}_turbcoal_true"))
    print(f"{seed:>4}   {off[-1]:12.4f}   {on[-1]:11.4f}   {on[-1] / off[-1]:8.2f}")

print(f"ratio of the seed averages, on / off: {sum(on) / sum(off):.2f}")
