from __future__ import annotations

from chianti_tools import rc


def test_rl_source_listing_uses_public_collection_name():
    sources = rc.available_rl_sources()
    assert "collection" in sources["c_ii"]
    assert "rc_collection" not in sources["c_ii"]
    assert "collection" in sources["o_ii"]


def test_rc_collection_alias_remains_backward_compatible():
    assert "collection" in rc.available_rl_sources("C++")
