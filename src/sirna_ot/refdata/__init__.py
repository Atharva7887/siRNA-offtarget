"""Reference acquisition, pinning and extraction (§3.1)."""

from sirna_ot.refdata.manifest import Manifest, ManifestEntry
from sirna_ot.refdata.sources import RefFile, resolve_files

__all__ = ["Manifest", "ManifestEntry", "RefFile", "resolve_files"]
