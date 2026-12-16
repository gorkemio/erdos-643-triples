"""Generate and verify non-star YE(n) avoiding families for n = 12, 15, 18 (n == 0 mod 3).

Construction (generalizing the n=9, m=30 non-star family discovered by Approach 1b):
  - Star centered at 0 minus ONE edge {0, 2, 3}: C(n-1, 2) - 1 edges.
  - Non-star edges on {1, ..., n-1}: a 2-petal sunflower {1, 2, 3}, {1, 4, 5} on 5 vertices
    plus (n - 6) // 3 pairwise disjoint triples on {6, ..., n-1}.
  - Total edges = (C(n-1, 2) - 1) + 2 + (n - 6) // 3 = C(n-1, 2) + (n - 3) // 3 = YE(n).
  - Max vertex degree = C(n-1, 2) - 1 < C(n-1, 2), so non-isomorphic to star+matching.
"""
from __future__ import annotations

import sys
from itertools import combinations
from pathlib import Path

WORKSPACE_ROOT = Path(__file__).resolve().parents[2]
if str(WORKSPACE_ROOT) not in sys.path:
    sys.path.insert(0, str(WORKSPACE_ROOT))

from search.extend.common import save_and_verify_candidate, ye_bound


def build_nonstar_sunflower(n: int):
    """Build the star-minus-1 + 2-petal-sunflower + matching family for n >= 9, n % 3 == 0."""
    assert n >= 9 and n % 3 == 0
    star = [list(c) for c in combinations(range(n), 3) if 0 in c and list(c) != [0, 2, 3]]
    sunflower = [[1, 2, 3], [1, 4, 5]]
    k = (n - 6) // 3
    matching = [[6 + 3 * i, 7 + 3 * i, 8 + 3 * i] for i in range(k)]
    return sorted(star + sunflower + matching)


def main() -> int:
    for n in (12, 15, 18):
        edges = build_nonstar_sunflower(n)
        assert len(edges) == ye_bound(n)
        ver = save_and_verify_candidate(
            n=n,
            edges=edges,
            method="star minus 1 edge + 2-petal sunflower + disjoint matching (generalized from n=9 ILP)",
            tag="nonstar_sunflower",
            promote_to_witnesses=True,
        )
        print(f"n={n} m={ver['m']} YE={ver['ye']} ok={ver['ok']} non_star={ver['non_star']} "
              f"max_deg={ver['max_deg']} witness={ver['witness_path']} cand={ver['candidate_path']}")
        print(f"  degs={ver['degrees']}")
        print(f"  verify={ver['verify_out']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
