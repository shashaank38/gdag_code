#!/usr/bin/env python3
"""Count total and classically-verifiable GDAGs by size.

Enumerates all GDAGs up to a maximum size and counts how many can be
proven to have C = I using the sufficient condition from Theorem 26.
This gives an overview of how effective the classification strategy is
at each node count.

Usage
-----
    python count_dags.py

Output
------
For each node count n, prints: n, total_GDAGs, classical_count
"""

import pyximport
pyximport.install()
import enumdags

# Maximum number of nodes to check
MAX_SIZE = 7

# Number of parallel processes (not currently used by enumdags)
NUM_PROCESSES = 7

if __name__ == '__main__':
    print("Counting GDAGs by size...")
    print(f"{'Nodes':<8} {'Total GDAGs':<15}")
    print("-" * 25)

    for n in range(1, MAX_SIZE + 1):
        enumdags.countdags(n, NUM_PROCESSES)
