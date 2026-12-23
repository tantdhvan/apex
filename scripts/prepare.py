#!/usr/bin/env python3
"""Download SNAP edge lists and reproduce the revenue maximization weights."""

import argparse
import gzip
import hashlib
import random
import zlib
from http.client import HTTPException
from pathlib import Path
from urllib.request import urlopen


# SNAP file stem, number of edges after preprocessing, RM seed, raw SHA-256.
GRAPHS = {
    "email": ("email-Eu-core", 24929, 44027,
              "23e0ca0bce21a053025e78f7e9691ac9210ae806a0689bd5edff3c3bac572d4c"),
    "facebook": ("facebook_combined", 88234, 44028,
                 "f41c026ed8af3cc3359f1ca5573d0605fb09ae0eefa34544b820fd8c6e2ef296"),
    "hepth": ("ca-HepTh", 25973, 44029,
              "8ce8a9aa75f0617d574a8109a6f8b189a9e38d214a6698ceaf25b2eecc873e90"),
}
# The archived Facebook input has CRLF line endings instead of SNAP's LF.
FACEBOOK_CRLF = "0abae749eec6d1d31ee667d2c82a027e7f2c5fa6453bdf00690bf8da794f8110"
DEFAULT_DIR = Path(__file__).resolve().parents[1] / "data"


def prepare(name, directory):
    stem, edges, seed, digest = GRAPHS[name]
    path = directory / f"{name}.txt"
    url = f"https://snap.stanford.edu/data/{stem}.txt.gz"
    cached = path.exists()
    if cached:
        data = path.read_bytes()
    else:
        print(f"Downloading {url}")
        try:
            with urlopen(url, timeout=60) as response:
                data = gzip.decompress(response.read())
        except (OSError, HTTPException, EOFError, zlib.error) as exc:
            raise ValueError(f"Could not download or decompress {url}: {exc}") from exc

    actual = hashlib.sha256(data).hexdigest()
    if actual != digest and not (cached and name == "facebook" and actual == FACEBOOK_CRLF):
        raise ValueError(f"SHA-256 mismatch for {path if cached else url}: {actual}")
    if not cached:
        path.write_bytes(data)

    # The solver assigns one draw to each distinct edge in lexicographic order.
    rng = random.Random(seed)
    weights = "".join(f"{rng.random()}\n" for _ in range(edges)).encode("ascii")
    output = directory / f"{name}.weights"
    if output.exists():
        if output.read_bytes() != weights:
            raise ValueError(f"{output} does not match seed {seed}. Move it aside and retry.")
    else:
        output.write_bytes(weights)
    print(f"{name}: verified graph and {edges} weights in {directory}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("graphs", nargs="*", metavar="GRAPH", help="email, facebook, hepth (default: all)")
    parser.add_argument("--data-dir", type=Path, default=DEFAULT_DIR, help="output directory (default: data/)")
    args = parser.parse_args()
    for name in args.graphs:
        if name not in GRAPHS:
            parser.error(f"unknown graph {name!r}. Choose from {', '.join(GRAPHS)}.")
    try:
        args.data_dir.mkdir(parents=True, exist_ok=True)
        for name in args.graphs or GRAPHS:
            prepare(name, args.data_dir)
    except (OSError, ValueError) as exc:
        parser.exit(1, f"prepare: {exc}\n")


if __name__ == "__main__":
    main()
