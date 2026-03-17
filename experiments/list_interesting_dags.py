#!/usr/bin/env python3
"""List all irreducibly interesting GDAGs for a given node count.

Enumerates GDAGs and outputs those where the sufficient condition for
C = I fails and the GDAG is irreducible. These are the GDAGs that
require further analysis (e.g., entropy cone computation) to determine
whether C actually differs from I.

Usage
-----
    python list_interesting_dags.py

Output
------
For each interesting GDAG: [[parent_letters], observable_letters]
"""

import pyximport
pyximport.install()
import enumdags
from bitfuncs import val2nice

# Number of nodes to enumerate
NUM_NODES = 6

# Number of parallel processes
NUM_PROCESSES = 7

if __name__ == '__main__':
    print(f"Listing interesting GDAGs with {NUM_NODES} nodes...")
    print("=" * 60)

    results = enumdags.enumdags(NUM_NODES, NUM_PROCESSES)
    count = 0

    for gdag in results:
        par_list = gdag[0]
        obs = gdag[1]
        par_nice = [val2nice(p) for p in par_list]
        obs_nice = val2nice(obs)
        print(f"  Parents: {par_nice},  Observable: {obs_nice}")
        count += 1

    print(f"\nTotal interesting GDAGs: {count}")
