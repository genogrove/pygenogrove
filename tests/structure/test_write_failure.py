"""
A write that fails after the file was opened raises RuntimeError.

/dev/full accepts the open and fails every write (Linux only).
"""

import os

import pytest

pytestmark = pytest.mark.skipif(not os.path.exists("/dev/full"),
                                reason="needs /dev/full")


def _pg():
    return pytest.importorskip("pygenogrove")


def _grove(pg):
    g = pg.Grove(3)
    a = g.insert("chr1", pg.GenomicCoordinate(".", 10, 20))
    b = g.insert("chr1", pg.GenomicCoordinate(".", 30, 40))
    g.add_edge(a, b)
    return g


def test_grove_serialize_write_failure_raises():
    pg = _pg()
    with pytest.raises(RuntimeError, match="Failed to write grove to file"):
        _grove(pg).serialize("/dev/full")


def test_to_sif_write_failure_raises():
    pg = _pg()
    with pytest.raises(RuntimeError, match="Failed to write SIF to file"):
        _grove(pg).to_sif("/dev/full")


def test_registry_serialize_write_failure_raises():
    pg = _pg()
    pg.Registry.reset()
    r = pg.Registry.instance()
    try:
        r.intern("ENSG001", {"name": "BRCA2"})
        with pytest.raises(RuntimeError, match="Failed to write registry to file"):
            r.serialize("/dev/full")
    finally:
        pg.Registry.reset()
