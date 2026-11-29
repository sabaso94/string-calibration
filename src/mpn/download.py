"""Fetch input files and check them against the pinned SHA-256 manifest."""

from __future__ import annotations

import hashlib
import time
from pathlib import Path

import pandas as pd
import requests

UNPINNED = "-"  # KEGG files are fetched live and never pinned or shipped
KEGG_PAUSE_S = 1.0
RETRIES = 3


class ChecksumError(RuntimeError):
    def __init__(self, path: Path, expected: str, actual: str):
        self.path, self.expected, self.actual = Path(path), expected, actual
        super().__init__(
            f"{self.path.name}: SHA-256 is {actual}, manifest pins {expected}. "
            "The upstream file has changed; update config/manifest.tsv deliberately "
            "or restore the pinned file."
        )


def sha256_of(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def verify(path: Path, sha256: str) -> None:
    actual = sha256_of(path)
    if actual != sha256:
        raise ChecksumError(path, sha256, actual)


def load_manifest(path) -> pd.DataFrame:
    return pd.read_csv(path, sep="\t", dtype=str, comment="#")[["file", "url", "sha256"]]


def fetch(url: str, dest: Path, sha256: str | None) -> str:
    """Stream ``url`` to ``dest`` and return its SHA-256.

    When ``sha256`` is given (and is not ``"-"``), a mismatch raises
    :class:`ChecksumError` and leaves no file at ``dest``.
    """
    dest = Path(dest)
    dest.parent.mkdir(parents=True, exist_ok=True)
    part = dest.with_name(dest.name + ".part")
    if "rest.kegg.jp" in url:
        time.sleep(KEGG_PAUSE_S)
    for attempt in range(1, RETRIES + 1):
        try:
            with requests.get(url, stream=True, timeout=120) as r:
                r.raise_for_status()
                h = hashlib.sha256()
                with open(part, "wb") as fh:
                    for block in r.iter_content(1 << 20):
                        fh.write(block)
                        h.update(block)
            break
        except (requests.ConnectionError, requests.Timeout):
            if attempt == RETRIES:
                raise
            time.sleep(5 * attempt)
    actual = h.hexdigest()
    if sha256 and sha256 != UNPINNED and actual != sha256:
        part.unlink()
        raise ChecksumError(dest, sha256, actual)
    part.replace(dest)
    return actual


def ensure(path: Path, url: str, sha256: str) -> None:
    """Make ``path`` present and verified: check an existing file, otherwise fetch it.

    An existing pinned file whose checksum differs raises :class:`ChecksumError`
    without touching the network, so a changed input stops the run before any
    analysis.
    """
    path = Path(path)
    if path.exists():
        if sha256 != UNPINNED:
            verify(path, sha256)
        return
    fetch(url, path, sha256)
