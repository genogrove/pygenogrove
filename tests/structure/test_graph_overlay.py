"""
Tests for the graph overlay (directed edges between keys) exposed on Grove.

Mirrors genogrove/tests/structure/graph_overlay_test.cpp, which is split into
two suites: ``GraphOverlayTest`` (edges between indexed keys) and
``ExternalKeyTest`` (edges involving graph-only keys outside the B+ tree index).

Covers add_edge / remove_edge / has_edge / get_neighbors / get_in_neighbors /
out_degree / in_degree / edge_count / vertex_count_with_edges / add_external_key.
"""

import gc
import weakref

import pytest


def _pg():
    return pytest.importorskip("pygenogrove")


# --------------------------------------------------------------------------- #
# GraphOverlayTest — edges between indexed keys
# --------------------------------------------------------------------------- #

def test_basic_edge_addition():
    pg = _pg()

    g = pg.Grove(3)
    a = g.insert("chr1", pg.GenomicCoordinate(".", 100, 200))
    b = g.insert("chr1", pg.GenomicCoordinate(".", 300, 400))
    c = g.insert("chr1", pg.GenomicCoordinate(".", 500, 600))

    g.add_edge(a, b)
    g.add_edge(a, c)

    assert g.out_degree(a) == 2
    assert g.out_degree(b) == 0
    assert g.has_edge(a, b)
    assert g.has_edge(a, c)
    assert not g.has_edge(b, a)  # directed

    neighbors = g.get_neighbors(a)
    starts = sorted(n.value.start for n in neighbors)
    assert starts == [300, 500]

    assert g.edge_count() == 2
    assert g.vertex_count_with_edges() == 1


def test_reverse_traversal_basic():
    """get_in_neighbors / in_degree mirror get_neighbors / out_degree from the
    target side."""
    pg = _pg()

    g = pg.Grove(3)
    a = g.insert("chr1", pg.GenomicCoordinate(".", 100, 200))
    b = g.insert("chr1", pg.GenomicCoordinate(".", 300, 400))
    c = g.insert("chr1", pg.GenomicCoordinate(".", 500, 600))

    g.add_edge(a, c)
    g.add_edge(b, c)

    assert g.in_degree(c) == 2
    assert g.in_degree(a) == 0
    sources = sorted(n.value.start for n in g.get_in_neighbors(c))
    assert sources == [100, 300]
    assert g.get_in_neighbors(a) == []


def test_reverse_traversal_direction_not_confused_with_forward():
    """A vertex with both an incoming and an outgoing edge: get_in_neighbors /
    in_degree must see only the incoming side, get_neighbors / out_degree only
    the outgoing side — the underlying graph_overlay files both directions in
    the same incidence bucket for a key, filtered by comparing edge.source /
    edge.target against it."""
    pg = _pg()

    g = pg.Grove(3)
    a = g.insert("chr1", pg.GenomicCoordinate(".", 100, 200))
    b = g.insert("chr1", pg.GenomicCoordinate(".", 300, 400))
    c = g.insert("chr1", pg.GenomicCoordinate(".", 500, 600))

    g.add_edge(a, b)  # incoming to b
    g.add_edge(b, c)  # outgoing from b

    assert g.in_degree(b) == 1
    assert g.out_degree(b) == 1
    assert [n.value.start for n in g.get_in_neighbors(b)] == [100]
    assert [n.value.start for n in g.get_neighbors(b)] == [500]


def test_in_neighbor_key_keeps_grove_alive():
    """A Key returned by get_in_neighbors keeps the Grove alive, so using it
    after every other handle is dropped must stay safe (use-after-free
    guard, mirrors test_neighbor_key_keeps_grove_alive for the reverse
    direction)."""
    pg = _pg()

    g = pg.Grove(3)
    a = g.insert("chr1", pg.GenomicCoordinate(".", 100, 200))
    b = g.insert("chr1", pg.GenomicCoordinate(".", 300, 400))
    g.add_edge(a, b)

    src = g.get_in_neighbors(b)[0]
    del g, a, b
    gc.collect()

    # The source key kept the Grove alive.
    assert src.value.start == 100


def test_edge_removal():
    pg = _pg()

    g = pg.Grove(3)
    a = g.insert("chr1", pg.GenomicCoordinate(".", 100, 200))
    b = g.insert("chr1", pg.GenomicCoordinate(".", 300, 400))
    g.add_edge(a, b)

    assert g.has_edge(a, b)
    assert g.remove_edge(a, b) is True
    assert g.has_edge(a, b) is False
    # removing a non-existent edge returns False
    assert g.remove_edge(a, b) is False


def test_edge_removal_leaves_other_edges():
    """Removing one edge from a multi-edge source keeps the rest."""
    pg = _pg()

    g = pg.Grove(5)
    a = g.insert("chr1", pg.GenomicCoordinate(".", 10, 20))
    b = g.insert("chr1", pg.GenomicCoordinate(".", 25, 35))
    c = g.insert("chr1", pg.GenomicCoordinate(".", 40, 50))
    g.add_edge(a, b)
    g.add_edge(a, c)
    assert g.out_degree(a) == 2

    assert g.remove_edge(a, b) is True
    assert g.out_degree(a) == 1
    neighbors = g.get_neighbors(a)
    assert len(neighbors) == 1
    assert neighbors[0].value.start == 40  # c remains


def test_is_empty():
    """A key with no outgoing edges: out_degree 0, empty neighbor list."""
    pg = _pg()

    g = pg.Grove(3)
    a = g.insert("chr1", pg.GenomicCoordinate(".", 10, 20))
    assert g.out_degree(a) == 0
    assert g.get_neighbors(a) == []
    assert g.edge_count() == 0
    assert g.vertex_count_with_edges() == 0


def test_edge_from_query_result_key():
    """Keys yielded by intersect() are the real stored keys, so edges built
    from them are visible when traversing from an insert()-returned key."""
    pg = _pg()

    g = pg.Grove(3)
    a = g.insert("chr1", pg.GenomicCoordinate(".", 100, 200))
    b = g.insert("chr1", pg.GenomicCoordinate(".", 300, 400))

    # recover `a` via a query and use it as the edge source
    found = list(g.intersect(pg.GenomicCoordinate(".", 100, 200), "chr1"))
    assert len(found) == 1
    g.add_edge(found[0], b)

    assert g.has_edge(a, b)
    assert g.out_degree(a) == 1


def test_branching_path_traversal():
    """A source with two targets reports out_degree 2 and both neighbors."""
    pg = _pg()

    g = pg.Grove(5)
    root = g.insert("chr1", pg.GenomicCoordinate(".", 100, 200))
    left = g.insert("chr1", pg.GenomicCoordinate(".", 300, 400))
    right = g.insert("chr1", pg.GenomicCoordinate(".", 500, 600))
    g.add_edge(root, left)
    g.add_edge(root, right)

    assert g.out_degree(root) == 2
    starts = sorted(n.value.start for n in g.get_neighbors(root))
    assert starts == [300, 500]
    assert g.vertex_count_with_edges() == 1


def test_linear_path_traversal():
    """Walk a 3-hop chain a -> b -> c -> d via get_neighbors."""
    pg = _pg()

    g = pg.Grove(3)
    a = g.insert("chr1", pg.GenomicCoordinate(".", 100, 200))
    b = g.insert("chr1", pg.GenomicCoordinate(".", 300, 400))
    c = g.insert("chr1", pg.GenomicCoordinate(".", 500, 600))
    d = g.insert("chr1", pg.GenomicCoordinate(".", 700, 800))
    g.add_edge(a, b)
    g.add_edge(b, c)
    g.add_edge(c, d)

    node = a
    visited = [node.value.start]
    for _ in range(3):
        nbrs = g.get_neighbors(node)
        assert len(nbrs) == 1
        node = nbrs[0]
        visited.append(node.value.start)
    assert visited == [100, 300, 500, 700]
    assert g.edge_count() == 3
    assert g.vertex_count_with_edges() == 3  # a, b, c each have one out-edge


def test_pointer_stability_across_splits():
    """A Key captured before many splits stays valid as an edge endpoint."""
    pg = _pg()

    g = pg.Grove(3)  # small order -> frequent splits
    first = g.insert("chr1", pg.GenomicCoordinate(".", 0, 50))
    for i in range(1, 60):
        g.insert("chr1", pg.GenomicCoordinate(".", i * 100, i * 100 + 50))
    last = g.insert("chr1", pg.GenomicCoordinate(".", 100_000, 100_050))

    # The pre-split key is still a usable edge endpoint.
    g.add_edge(first, last)
    assert g.has_edge(first, last)
    assert g.out_degree(first) == 1
    assert g.get_neighbors(first)[0].value.start == 100_000


def test_add_edge_none_raises():
    pg = _pg()

    g = pg.Grove(3)
    a = g.insert("chr1", pg.GenomicCoordinate(".", 100, 200))
    with pytest.raises((ValueError, TypeError)):
        g.add_edge(a, None)


def test_get_neighbors_none_raises():
    pg = _pg()

    g = pg.Grove(3)
    with pytest.raises((ValueError, TypeError)):
        g.get_neighbors(None)


def test_graph_read_remove_methods_reject_none():
    """The read/remove graph methods reject a None key with a clear error,
    rather than silently returning False/0 and masking a caller bug."""
    pg = _pg()
    g = pg.Grove(3)
    a = g.insert("chr1", pg.GenomicCoordinate(".", 10, 20))
    b = g.insert("chr1", pg.GenomicCoordinate(".", 30, 40))
    g.add_edge(a, b)

    for call in (
        lambda: g.has_edge(None, b),
        lambda: g.has_edge(a, None),
        lambda: g.out_degree(None),
        lambda: g.in_degree(None),
        lambda: g.get_in_neighbors(None),
        lambda: g.remove_edge(None, b),
        lambda: g.remove_edge(a, None),
        lambda: g.remove_edges_from(None),
        lambda: g.remove_edges_to(None),
        lambda: g.remove_all_edges(None),
        lambda: g.get_edges(None),
        lambda: g.get_neighbors_if(None, lambda meta: True),
        lambda: g.get_in_edges(None),
        lambda: g.get_in_neighbors_if(None, lambda meta: True),
    ):
        with pytest.raises(TypeError):
            call()

    # None of the rejected calls mutated the graph.
    assert g.edge_count() == 1


def test_neighbor_key_keeps_grove_alive():
    """A Key returned by get_neighbors keeps the Grove alive, so using it
    after every other handle is dropped must stay safe (use-after-free
    guard, not just a failed assertion)."""
    pg = _pg()

    g = pg.Grove(3)
    a = g.insert("chr1", pg.GenomicCoordinate(".", 100, 200))
    b = g.insert("chr1", pg.GenomicCoordinate(".", 300, 400))
    g.add_edge(a, b)

    nbr = g.get_neighbors(a)[0]
    del g, a, b
    gc.collect()

    # The neighbor key kept the Grove alive.
    assert nbr.value.start == 300


# --------------------------------------------------------------------------- #
# ExternalKeyTest — edges involving graph-only keys outside the index
# --------------------------------------------------------------------------- #

def test_basic_external_key_creation():
    pg = _pg()

    g = pg.Grove(3)
    exon = g.insert("chr1", pg.GenomicCoordinate(".", 1000, 1200))
    enhancer = g.add_external_key(pg.GenomicCoordinate(".", 5000, 5500))
    g.add_edge(exon, enhancer)

    # external key is not part of the index
    assert g.size() == 1
    assert g.has_edge(exon, enhancer)

    neighbors = g.get_neighbors(exon)
    assert len(neighbors) == 1
    assert neighbors[0].value.start == 5000


def test_external_key_keeps_grove_alive():
    pg = _pg()
    g = pg.Grove(3)
    enhancer = g.add_external_key(pg.GenomicCoordinate(".", 5000, 5500))
    ref = weakref.ref(g)
    del g
    gc.collect()
    assert ref() is not None
    assert enhancer.value.start == 5000


def test_external_keys_not_in_spatial_queries():
    pg = _pg()

    g = pg.Grove(3)
    exon = g.insert("chr1", pg.GenomicCoordinate(".", 1000, 1200))
    enhancer = g.add_external_key(pg.GenomicCoordinate(".", 5000, 5500))
    g.add_edge(exon, enhancer)

    # external keys are not returned by intersect()
    hits = g.intersect(pg.GenomicCoordinate(".", 5000, 5500))
    assert len(hits) == 0


def test_edges_between_indexed_and_external():
    """Edges in all three directions: indexed->external, external->indexed,
    external->external."""
    pg = _pg()

    g = pg.Grove(5)
    exon = g.insert("chr1", pg.GenomicCoordinate(".", 1000, 1200))
    enh = g.add_external_key(pg.GenomicCoordinate(".", 5000, 5500))
    prom = g.add_external_key(pg.GenomicCoordinate(".", 500, 600))

    g.add_edge(exon, enh)   # indexed -> external
    g.add_edge(prom, exon)  # external -> indexed
    g.add_edge(prom, enh)   # external -> external

    assert g.edge_count() == 3
    assert g.has_edge(exon, enh)
    assert g.has_edge(prom, exon)
    assert g.has_edge(prom, enh)
    assert g.out_degree(prom) == 2
    assert g.out_degree(exon) == 1
    assert g.out_degree(enh) == 0
    assert g.vertex_count_with_edges() == 2  # exon and prom are sources


def test_mixed_graph_with_external_keys():
    """Traverse external -> external -> indexed (enhancer -> TF -> gene)."""
    pg = _pg()

    g = pg.Grove(5)
    gene = g.insert("chr1", pg.GenomicCoordinate(".", 1000, 1500))
    tf = g.add_external_key(pg.GenomicCoordinate(".", 0, 0))
    enhancer = g.add_external_key(pg.GenomicCoordinate(".", 50000, 50500))

    g.add_edge(enhancer, tf)
    g.add_edge(tf, gene)

    step1 = g.get_neighbors(enhancer)
    assert len(step1) == 1
    step2 = g.get_neighbors(step1[0])
    assert len(step2) == 1
    assert step2[0].value.start == 1000  # reached the indexed gene


def test_pointer_stability_for_external_keys():
    """Many external keys keep stable identity for edge construction."""
    pg = _pg()

    g = pg.Grove(3)
    ext = [g.add_external_key(pg.GenomicCoordinate(".", i * 1000, i * 1000 + 500))
           for i in range(100)]
    # Early-created keys must still be valid endpoints after later additions.
    for i in range(99):
        g.add_edge(ext[i], ext[i + 1])
    assert g.edge_count() == 99
    assert g.out_degree(ext[0]) == 1
    assert g.get_neighbors(ext[0])[0].value.start == 1000


# --------------------------------------------------------------------------- #
# Ownership — edges only between live keys of this grove
# --------------------------------------------------------------------------- #

def _two_keys(pg):
    g = pg.Grove(3)
    a = g.insert("chr1", pg.GenomicCoordinate(".", 100, 200))
    b = g.insert("chr1", pg.GenomicCoordinate(".", 300, 400))
    return g, a, b


def _assert_rejected(g, good, bad):
    with pytest.raises(ValueError, match="not a live key"):
        g.add_edge(good, bad)
    with pytest.raises(ValueError, match="not a live key"):
        g.add_edge(bad, good)
    with pytest.raises(ValueError, match="not a live key"):
        g.add_edge(good, bad, {"w": 1})
    with pytest.raises(ValueError, match="not a live key"):
        g.link_if([good, bad], lambda s, t: True)
    with pytest.raises(ValueError, match="not a live key"):
        g.link_with([good, bad], lambda s, t: 1)
    assert g.edge_count() == 0


def test_edges_reject_key_of_another_grove():
    pg = _pg()
    g, a, _ = _two_keys(pg)
    _, foreign, _ = _two_keys(pg)
    _assert_rejected(g, a, foreign)


def test_edges_reject_removed_key():
    pg = _pg()
    g, a, b = _two_keys(pg)
    assert g.remove_key("chr1", b)
    _assert_rejected(g, a, b)


def test_edges_reject_grove_view_key(tmp_path):
    pg = _pg()
    g, a, _ = _two_keys(pg)
    path = str(tmp_path / "view.gg")
    g.serialize(path)
    view = pg.GroveView.open(path)
    view_key = next(iter(view.intersect(pg.GenomicCoordinate(".", 100, 200), "chr1")))
    _assert_rejected(g, a, view_key)


def test_ownership_check_follows_later_mutations():
    """The first check caches the live keys; inserts, remove_key() and
    compact() after it must keep the answer right."""
    pg = _pg()
    g, a, b = _two_keys(pg)
    g.add_edge(a, b)  # first check: builds the cache

    c = g.insert("chr1", pg.GenomicCoordinate(".", 500, 600))
    bulk = g.insert_bulk(
        "chr2", [(pg.GenomicCoordinate(".", i * 100, i * 100 + 50), {"i": i}) for i in range(20)])
    ext = g.add_external_key(pg.GenomicCoordinate(".", 900, 950))
    g.add_edge(a, c)
    g.add_edge(c, bulk[-1])
    g.add_edge(bulk[0], ext)
    g.link_if([a, c, bulk[5], ext], lambda s, t: False)
    assert g.edge_count() == 4

    assert g.remove_key("chr2", bulk[7])
    with pytest.raises(ValueError, match="not a live key"):
        g.add_edge(a, bulk[7])
    with pytest.raises(ValueError, match="not a live key"):
        g.link_if([a, bulk[7]], lambda s, t: True)

    g.compact()  # indexed keys move; only re-queried keys are valid
    fresh = list(g.intersect(pg.GenomicCoordinate(".", 0, 10_000), "chr2"))
    assert len(fresh) == 19
    g.add_edge(fresh[1], ext)
    assert g.has_edge(fresh[1], ext)


def test_link_if_accepts_external_keys():
    pg = _pg()
    g, a, _ = _two_keys(pg)
    ext = g.add_external_key(pg.GenomicCoordinate(".", 900, 950))
    g.link_if([a, ext], lambda s, t: True)
    assert g.has_edge(a, ext)


if __name__ == "__main__":
    pytest.main([__file__, "-v"])
