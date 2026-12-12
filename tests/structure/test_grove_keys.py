"""
keys(index=None) on the eager groves lists every indexed Key.
"""

import gc
import itertools
import weakref

import pytest


def _pg():
    return pytest.importorskip("pygenogrove")


_KMERS = ["".join(p) for p in itertools.product("ACGT", repeat=3)]


def _groves(pg):
    """grove class name -> (class, value for i, insert(grove, index, value, i))."""
    def coord(i):
        return pg.GenomicCoordinate(".", 10 * i, 10 * i + 5)

    return {
        "Grove": (pg.Grove, coord, lambda g, idx, v, i: g.insert(idx, v)),
        "BedGrove": (pg.BedGrove, coord,
                     lambda g, idx, v, i: g.insert(idx, v, pg.BedEntry(idx, 10 * i, 10 * i + 6))),
        "GffGrove": (pg.GffGrove, coord,
                     lambda g, idx, v, i: g.insert(idx, v, pg.GffEntry(idx, 10 * i + 1, 10 * i + 6, "gene"))),
        "NumericGrove": (pg.NumericGrove, pg.Numeric, lambda g, idx, v, i: g.insert(idx, v)),
        "KmerGrove": (pg.KmerGrove, lambda i: pg.Kmer(_KMERS[i]),
                      lambda g, idx, v, i: g.insert(idx, v)),
    }


@pytest.mark.parametrize("name", ["Grove", "BedGrove", "GffGrove", "NumericGrove", "KmerGrove"])
def test_keys_lists_every_key_in_order(name):
    pg = _pg()
    cls, value, insert = _groves(pg)[name]
    g = cls(3)
    assert g.keys() == []

    n = 50
    for i in [(j * 37) % n for j in range(n)]:  # out of order, enough to split nodes
        insert(g, "a", value(i), i)
    for i in range(n, n + 3):
        insert(g, "b", value(i), i)

    a = g.keys("a")
    assert len(a) == n
    assert a == sorted(a)
    assert sorted(str(k.value) for k in a) == sorted(str(value(i)) for i in range(n))
    assert len(g.keys("b")) == 3
    assert len(g.keys()) == n + 3
    assert g.keys("no_such_index") == []


def test_keys_keep_grove_alive():
    pg = _pg()
    g = pg.NumericGrove(3)
    g.insert("ids", pg.Numeric(5))
    keys = g.keys()
    ref = weakref.ref(g)
    del g
    gc.collect()
    assert ref() is not None
    assert keys[0].value.value == 5


def test_keys_excludes_external_and_removed_keys():
    pg = _pg()
    g = pg.Grove(3)
    kept = g.insert("chr1", pg.GenomicCoordinate(".", 1, 2))
    gone = g.insert("chr1", pg.GenomicCoordinate(".", 3, 4))
    g.add_external_key(pg.GenomicCoordinate(".", 5, 6))
    assert g.remove_key("chr1", gone)
    assert g.keys() == [kept]


def test_keys_after_round_trip(tmp_path):
    pg = _pg()
    g = pg.Grove(3)
    for i in range(10):
        g.insert("chr1", pg.GenomicCoordinate("+", i, i + 1), {"i": i})
    path = str(tmp_path / "g.gg")
    g.serialize(path)
    loaded = pg.Grove.deserialize(path).keys("chr1")
    assert [k.data for k in loaded] == [{"i": i} for i in range(10)]


def test_keys_after_bulk_insert_and_compact():
    pg = _pg()
    g = pg.Grove(4)
    items = [(pg.GenomicCoordinate(".", i * 10, i * 10 + 5), {"i": i}) for i in range(40)]
    g.insert_bulk("chr1", items)
    assert [k.data["i"] for k in g.keys("chr1")] == list(range(40))

    for k in g.keys("chr1")[:20]:
        g.remove_key("chr1", k)
    g.compact()
    assert [k.data["i"] for k in g.keys()] == list(range(20, 40))
