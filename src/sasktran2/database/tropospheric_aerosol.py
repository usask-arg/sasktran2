"""Verified cache for the MERRA2 tropospheric aerosol catalogue.

The catalogue is downloaded on first use from the SASKTRAN2 standard
database server and checked against a pinned SHA-256 checksum.
"""

from __future__ import annotations

from pathlib import Path

import xarray as xr

from .base import CachedDatabase, _sha256
from .web import StandardDatabase, WebDatabase

_FILES = {
    "v1": (
        "tropospheric_aerosol_v1.nc",
        "6b69b5c156c975001da81db8194d7ad8a5ce768a8db3964f876f8672dc7391cb",
    )
}


class TroposphericAerosolDatabase(StandardDatabase):
    """Cache the compact MERRA2-derived aerosol reference catalogue.

    The catalogue is served from the standard database, but unlike other
    standard database files it is checked against a pinned checksum.
    """

    def __init__(self, version: str = "v1", db_root: str | Path | None = None):
        if version not in _FILES:
            msg = (
                f"Unsupported tropospheric aerosol catalogue version {version!r}; "
                f"available: {list(_FILES)}"
            )
            raise ValueError(msg)
        self.version = version
        self._filename, self._checksum = _FILES[version]
        self._rel_path = Path("merra2/tropospheric_aerosol_scenarios") / version
        # StandardDatabase.__init__ sets only the server URL, so set up the
        # local cache folder separately.
        StandardDatabase.__init__(self)
        CachedDatabase.__init__(
            self,
            None if db_root is None else Path(db_root),
            rel_path=self._rel_path,
        )

    @property
    def url(self) -> str:
        """Download location of this catalogue version."""
        return f"{self._url}{self._rel_path.as_posix()}/{self._filename}"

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
        if self._checksum is None:
            self._verify(destination)
        # Download through the same code as StandardDatabase.path, but into
        # this database's cache folder so that db_root is honoured.
        web = WebDatabase(self.url, db_root=self._db_root)
        web.load()
        if not destination.exists():
            msg = (
                "Could not download the tropospheric aerosol catalogue from "
                f"{self.url}. Save it manually as {destination} or pass path= "
                "to load a local copy"
            )
            raise FileNotFoundError(msg)
        self._verify(destination)
        return destination

    def load_ds(self, key: str = "", **kwargs) -> xr.Dataset:
        """Load raw catalogue arrays and close the file."""
        with xr.open_dataset(self.path(key)) as data:
            return data.load()

    def clear(self):
        """Remove only this version's cached file."""
        (self._db_root / self._filename).unlink(missing_ok=True)
