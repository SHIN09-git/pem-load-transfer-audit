"""Reprice the same continuous cone before the last frequency is included."""

import gzip
import json

from fit import find
from masking import ALL, project
from spectra import RESULTS, read


def main():
    rows = []
    for i, s in enumerate(read()):
        sub = project(s, ALL >> 1)
        r, (_k, lo, hi, _n) = find(sub)
        assert hi - lo <= 10000
        if (i + 1) % 100 == 0:
            print(i + 1, lo, hi, flush=True)
        rows.append(json.dumps(r, separators=(",", ":")))
    (RESULTS / "prefix_witnesses.jsonl.gz").write_bytes(
        gzip.compress(("\n".join(rows) + "\n").encode("utf8"), mtime=0)
    )


if __name__ == "__main__":
    main()
