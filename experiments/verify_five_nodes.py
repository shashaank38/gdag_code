#!/usr/bin/env python3
"""Verify the e-separation theorem on all 5-node GDAGs.

Enumerates all candidate 5-node GDAGs (without reducibility filtering)
and checks whether the OLD e-separation theorem can verify each one
as interesting. Reports which GDAGs are verified and which remain
unchecked.

This was used to compare the power of the old vs. new theorem
formulations.

Usage
-----
    python verify_five_nodes.py
"""

import pyximport
pyximport.install()
import enumdags
import eseparation_functions
import bitfuncs

NUM_NODES = 5

if __name__ == '__main__':
    print(f"Verifying old theorem on all {NUM_NODES}-node GDAG candidates...")
    print("=" * 70)

    # Get all candidates (without reducibility check)
    candidates = enumdags.find_candidates(NUM_NODES, False)

    # Extract parent arrays and observable bitstrings
    par_list = []
    obs_list = []
    for item in candidates:
        par_list.append(list(item[1]))
        obs_list.append(item[2])

    verified_count = 0

    for idx in range(len(par_list)):
        parent = par_list[idx]
        obs = obs_list[idx]

        # Search for (X, Y, Z, W) satisfying the old theorem
        found = False
        for x in enumdags.subsetsof(obs):
            for y in enumdags.subsetsof(obs & ~x):
                for z in enumdags.subsetsof(obs & ~x & ~y):
                    w = obs & ~x & ~y & ~z
                    if x | y | z | w == obs and x != 0 and y != 0:
                        if eseparation_functions.old_theorem(x, y, z, w, parent, obs):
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

    print(f"\nVerified: {verified_count} / {len(par_list)}")
