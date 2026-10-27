"""SIMBAD server fallback (not in IDL): primary, then the Harvard mirror, short timeout,
clear error when both are down (seen 2026-10-26: CDS and Harvard both unreachable)."""
import pytest

from mircx_pycal import aliases


class _Table(list):
    def __getitem__(self, key):
        return {"main_id": ["HD 1"]} [key] if isinstance(key, str) else super().__getitem__(key)


def _client_factory(behaviour):
    def factory(server):
        class Client:
            def query_object(self, name):
                return behaviour[server]()
        return Client()
    return factory


def test_mirror_used_when_primary_fails(monkeypatch):
    def down():
        raise OSError("connection timed out")
    monkeypatch.setattr(aliases, "_simbad_client", _client_factory(
        {"simbad.cds.unistra.fr": down, "simbad.harvard.edu": lambda: _Table([0])}))
    assert aliases.simbad_main_id("HD 1") == "HD 1"


def test_all_servers_down_raises(monkeypatch):
    from pyvo.dal.exceptions import DALServiceError

    def down():
        raise DALServiceError("no answer")
    monkeypatch.setattr(aliases, "_simbad_client", _client_factory(
        {"simbad.cds.unistra.fr": down, "simbad.harvard.edu": down}))
    with pytest.raises(aliases.SimbadUnavailable, match="harvard"):
        aliases.simbad_main_id("HD 1")


def test_other_errors_propagate(monkeypatch):
    def bug():
        raise ValueError("not a network problem")
    monkeypatch.setattr(aliases, "_simbad_client", _client_factory(
        {"simbad.cds.unistra.fr": bug, "simbad.harvard.edu": bug}))
    with pytest.raises(ValueError):
        aliases.simbad_main_id("HD 1")


def test_cache_serves_main_id_offline(tmp_path, monkeypatch):
    cache = tmp_path / "c.json"
    cache.write_text('{"main:HD_1": "HD 1"}')
    monkeypatch.setattr(aliases, "simbad_main_id", lambda n: pytest.fail("went online"))
    assert aliases.Simbad(cache).main_id("HD_1") == "HD 1"
