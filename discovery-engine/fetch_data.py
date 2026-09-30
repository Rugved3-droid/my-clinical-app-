"""Download the Stage 0 primary dataset.

Both modalities come from the scPerturb harmonisation of Frangieh & Izar 2021
(Zenodo, CC-BY-4.0, no sign-in). The upstream Single Cell Portal copy
(SCP1064) requires a Broad account, and the raw data is gated under
DUOS-000124, so the Zenodo record is the reproducible entry point.
"""
from __future__ import annotations

import subprocess
import sys

import config as C

RECORD = "13350497"
FILES = {
    C.PRIMARY["protein_h5ad"]: "FrangiehIzar2021_protein.h5ad",
    C.PRIMARY["rna_h5ad"]: "FrangiehIzar2021_RNA.h5ad",
}


def main() -> int:
    C.DATA.mkdir(parents=True, exist_ok=True)
    for dest, name in FILES.items():
        if dest.exists():
            print(f"[fetch] {name} already present ({dest.stat().st_size/1e6:,.0f} MB)")
            continue
        url = f"https://zenodo.org/records/{RECORD}/files/{name}?download=1"
        print(f"[fetch] downloading {name} ...")
        rc = subprocess.call(["curl", "-sSL", "--retry", "4", "--retry-delay", "2",
                              "-o", str(dest), url])
        if rc != 0:
            print(f"[fetch] FAILED ({rc}): {name}", file=sys.stderr)
            return rc
        print(f"[fetch] {name}: {dest.stat().st_size/1e6:,.0f} MB")
    return 0


if __name__ == "__main__":
    sys.exit(main())
