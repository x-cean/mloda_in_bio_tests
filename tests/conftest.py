import pytest

import bio_plugins._cache as _cache


@pytest.fixture(autouse=True)
def isolated_cache(tmp_path, monkeypatch):
    """Never let a test read or write the real .mloda_cache directory."""
    monkeypatch.setattr(_cache, "CACHE_DIR", tmp_path / "cache")
    monkeypatch.setattr(_cache, "_refresh", False)
