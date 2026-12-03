"""Verified cache for the MERRA2 tropospheric aerosol catalogue.

The catalogue is downloaded on first use from the SASKTRAN2 standard
database server and checked against a pinned SHA-256 checksum.
"""

from __future__ import annotations

import hashlib
import shutil
import tempfile
import urllib.request
from pathlib import Path

import xarray as xr

from .base import CachedDatabase

_BASE_URL = "https://arg.usask.ca/sasktranfiles/sasktran2_db/v_latest/"

_FILES = {
    "v1": (
        "tropospheric_aerosol_v1.nc",
        "6b69b5c156c975001da81db8194d7ad8a5ce768a8db3964f876f8672dc7391cb",
    )
}

_DOWNLOAD_TIMEOUT_S = 60


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _download(url: str, destination: Path):
    """Write the body of ``url`` to ``destination``."""
    with (
        urllib.request.urlopen(url, timeout=_DOWNLOAD_TIMEOUT_S) as response,
        destination.open("wb") as stream,
    ):
        shutil.copyfileobj(response, stream)


class TroposphericAerosolDatabase(CachedDatabase):
    """Cache the compact MERRA2-derived aerosol reference catalogue."""

    def __init__(self, version: str = "v1", db_root: str | Path | None = None):
        if version not in _FILES:
            msg = (
                f"Unsupported tropospheric aerosol catalogue version {version!r}; "
                f"available: {list(_FILES)}"
            )
            raise ValueError(msg)
        self.version = version
        self._filename, self._checksum = _FILES[version]
        self._rel_path = (
            Path("climatology/merra2/tropospheric_aerosol_scenarios") / version
        )
        super().__init__(
            None if db_root is None else Path(db_root),
            rel_path=self._rel_path,
        )

    @property
    def url(self) -> str:
        """Download location of this catalogue version."""
        return f"{_BASE_URL}{self._rel_path.as_posix()}/{self._filename}"

    def _verify(self, path: Path):
        if self._checksum is None:
            msg = (
                f"Tropospheric aerosol catalogue {self.version} has no published "
                "checksum; pass path= to load a locally built catalogue"
            )
            raise FileNotFoundError(msg)
        if _sha256(path) != self._checksum:
            msg = (
                f"Tropospheric aerosol catalogue checksum mismatch for {path}; "
                "remove the damaged cache entry to download it again"
            )
            raise OSError(msg)

    def path(self, key: str = "", **kwargs) -> Path:
        """Return the verified catalogue, downloading it on first use."""
        if key not in ("", self._filename):
            msg = f"Catalogue contains only {self._filename}, not {key!r}"
            raise ValueError(msg)
        destination = self._db_root / self._filename
        if destination.exists():
            self._verify(destination)
            return destination
        if self._checksum is None:
            self._verify(destination)
        self._db_root.mkdir(parents=True, exist_ok=True)
        with tempfile.NamedTemporaryFile(
            dir=self._db_root, suffix=".partial", delete=False
        ) as stream:
            temporary = Path(stream.name)
        try:
            try:
                _download(self.url, temporary)
            except OSError as error:
                msg = (
                    "Could not download the tropospheric aerosol catalogue from "
                    f"{self.url}: {error}. Save it manually as {destination} "
                    "or pass path= to load a local copy"
                )
                raise OSError(msg) from error
            self._verify(temporary)
            temporary.replace(destination)
        finally:
            temporary.unlink(missing_ok=True)
        return destination

    def load_ds(self, key: str = "", **kwargs) -> xr.Dataset:
        """Load raw catalogue arrays and close the file."""
        with xr.open_dataset(self.path(key)) as data:
            return data.load()

    def clear(self):
        """Remove only this version's cached file."""
        (self._db_root / self._filename).unlink(missing_ok=True)
