#!/usr/bin/env python3
"""Verify the corrected e-separation theorem on interesting GDAGs.

Enumerates all interesting GDAGs of a given size and checks whether
the corrected (new) e-separation theorem can verify each one.
Restricts to single-element X and Y sets for tractability.

Usage
-----
    python verify_new_theorem.py
"""

import pyximport
pyximport.install()
import enumdags
import eseparation_functions
import bitfuncs

# Number of nodes to check
NUM_NODES = 5

if __name__ == '__main__':
    print(f"Verifying new theorem on {NUM_NODES}-node interesting GDAGs...")
    print("=" * 70)

    interesting_gdags = enumdags.enumdags(NUM_NODES, 1)
    verified_count = 0

    for gdag in interesting_gdags:
        obs = gdag[1]
        parent = gdag[0]

        # Search for (X, Y, Z, W) with singleton X, Y
        found = False
        for x in enumdags.subsetsof(obs):
            for y in enumdags.subsetsof(obs & ~x):
                for z in enumdags.subsetsof(obs & ~x & ~y):
                    w = obs & ~x & ~y & ~z
                    if (len(eseparation_functions.arr(x)) == 1 and
                            len(eseparation_functions.arr(y)) == 1):
                        if eseparation_functions.new_theorem(x, y, z, w, parent, obs):
                            par_nice = [bitfuncs.val2nice(p) for p in parent]
                            obs_nice = bitfuncs.val2nice(obs)
                            print(f"  Verified: {par_nice}, obs={obs_nice}")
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
            par_nice = [bitfuncs.val2nice(p) for p in parent]
            obs_nice = bitfuncs.val2nice(obs)
            print(f"  Unchecked: {par_nice}, obs={obs_nice}")

    print(f"\nTotal verified: {verified_count}")
