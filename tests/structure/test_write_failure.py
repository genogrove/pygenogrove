"""
A write that fails after the file was opened raises RuntimeError.

/dev/full accepts the open and fails every write (Linux only). The output is
made larger than the stream buffer so the failure shows before the file closes.
"""

import os
import random

import pytest

pytestmark = pytest.mark.skipif(not os.path.exists("/dev/full"),
                                reason="needs /dev/full")

N = 3000


def _pg():
    return pytest.importorskip("pygenogrove")


def _noise(rng):
    return f"{rng.getrandbits(256):064x}"  # does not compress away


def _grove(pg):
    rng = random.Random(0)
    g = pg.Grove(8)
    for i in range(N):
        g.insert("chr1", pg.GenomicCoordinate(".", 2 * i, 2 * i + 1), {"s": _noise(rng)})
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
    rng = random.Random(0)
    pg.Registry.reset()
    r = pg.Registry.instance()
    try:
        for i in range(N):
            r.intern(f"key{i}", {"s": _noise(rng)})
        with pytest.raises(RuntimeError, match="Failed to write registry to file"):
            r.serialize("/dev/full")
    finally:
        pg.Registry.reset()
