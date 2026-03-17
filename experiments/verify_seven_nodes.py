#!/usr/bin/env python3
"""Verify the new theorem on specific 7-node GDAGs from a hardcoded list.

Tests the corrected e-separation theorem on a curated list of 7-node
GDAGs that were identified as interesting by the enumeration process.
The GDAGs are specified in letter notation and converted to bitstrings
for processing.

Usage
-----
    python verify_seven_nodes.py
"""

import pyximport
pyximport.install()
import enumdags
import eseparation_functions
import bitfuncs

# Curated list of interesting 7-node GDAGs in [parents_list, obs] format.
# Parents are given as letter strings (e.g., 'BC' means parents are B and C).
# Observable nodes are given as a single letter string.
GDAG_LIST = [
    (['', '', '', 'BC', 'AC', 'ABE', 'ABDF'], 'DEFG'),
    (['', '', '', 'BC', 'AC', 'ABE', 'AD'], 'DEFG'),
    (['', '', '', 'BC', 'AC', 'ABE', 'ADF'], 'DEFG'),
    (['', '', '', 'C', 'BCD', 'ADE', 'AB'], 'CEFG'),
    (['', '', '', 'C', 'BD', 'ACDE', 'AB'], 'CEFG'),
    (['', '', '', 'C', 'BCD', 'ACDE', 'AB'], 'DEFG'),
    (['', '', '', 'BC', 'AC', 'ABE', 'ABD'], 'DEFG'),
    (['', '', '', 'BC', 'AC', 'BE', 'ADF'], 'DEFG'),
    (['', '', '', 'BC', 'AD', 'ACE', 'ABF'], 'DEFG'),
    (['', '', '', 'AC', 'BC', 'AE', 'ABDF'], 'DEFG'),
    (['', '', '', 'AC', 'ABD', 'BC', 'A'], 'DEFG'),
    (['', '', '', 'C', 'BCD', 'ACE', 'AB'], 'DEFG'),
    (['', '', '', 'A', 'CD', 'BDE', 'BC'], 'AEFG'),
    (['', '', '', '', 'BCD', 'ACDE', 'AB'], 'CEFG'),
    (['', '', '', 'C', 'BCD', 'ACDE', 'AB'], 'CEFG'),
    (['', '', '', 'BC', 'AD', 'CE', 'ABEF'], 'DEFG'),
    (['', '', '', 'BC', 'AD', 'CE', 'ABF'], 'DEFG'),
    (['', '', '', 'BC', 'C', 'ACDE', 'AB'], 'DEFG'),
    (['', '', '', 'BC', 'AD', 'ACE', 'ABEF'], 'DEFG'),
    (['', '', '', 'AC', 'BD', 'BCE', 'AEF'], 'DEFG'),
]

if __name__ == '__main__':
    print("Verifying new theorem on curated 7-node GDAGs...")
    print("=" * 70)

    verified_count = 0

    for parents_str, obs_str in GDAG_LIST:
        # Convert letter notation to bitstrings
        parent = [bitfuncs.nice2val(p) for p in parents_str]
        obs = bitfuncs.nice2val(obs_str)

        # Search for (X, Y, Z, W) with singleton X, Y
        found = False
        for x in enumdags.subsetsof(obs):
            for y in enumdags.subsetsof(obs & ~x):
                for z in enumdags.subsetsof(obs & ~x & ~y):
                    w = obs & ~x & ~y & ~z
                    if (len(eseparation_functions.arr(x)) == 1 and
                            len(eseparation_functions.arr(y)) == 1):
                        if eseparation_functions.new_theorem(x, y, z, w, parent, obs):
                            print(f"  Verified: {parents_str}, obs={obs_str}")
                            print(f"    (X,Y,Z,W) = ({bitfuncs.val2nice(x)}, "
                                  f"{bitfuncs.val2nice(y)}, {bitfuncs.val2nice(z)}, "
                                  f"{bitfuncs.val2nice(w)})")
                            verified_count += 1
                            found = True
                            break
                else:
                    continue
                break
            else:
                continue
            break

        if not found:
            print(f"  Unchecked: {parents_str}, obs={obs_str}")

    print(f"\nVerified: {verified_count} / {len(GDAG_LIST)}")
    print(f"Unchecked: {len(GDAG_LIST) - verified_count}")
