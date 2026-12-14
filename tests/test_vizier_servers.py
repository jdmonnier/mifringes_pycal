"""VizieR server fallback (not in IDL): CDS, then the Harvard mirror (seen 2026-12-13:
CDS VizieR answering 404 while Harvard worked)."""
import pytest

from mircx_pycal import calibrators


def _fake_vizier(down):
    class Fake:
        def __init__(self, vizier_server=None, **kw):
            self.server = vizier_server

        def query_region(self, *a, **kw):
            if self.server in down:
                raise OSError("404 Client Error")
            return []
    return Fake


def test_mirror_used_when_cds_fails(monkeypatch):
    import astroquery.vizier
    monkeypatch.setattr(astroquery.vizier, "Vizier", _fake_vizier({calibrators.VIZIER_SERVERS[0]}))
    assert calibrators.Catalogs().jsdc(10.0, 20.0) is None


def test_all_servers_down_raises(monkeypatch):
    import astroquery.vizier
    monkeypatch.setattr(astroquery.vizier, "Vizier", _fake_vizier(set(calibrators.VIZIER_SERVERS)))
    with pytest.raises(OSError):
        calibrators.Catalogs().jsdc(10.0, 20.0)
