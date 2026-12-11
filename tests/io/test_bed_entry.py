"""
Tests for the BED value types (BedEntry + BlockInfo / ThickInfo / RgbColor).

Mirrors the data carriers from genogrove/include/genogrove/io/bed_reader.hpp.
The bed_reader file iterator itself is not bound yet; these cover only the
entry value types exposed for the data-carrying grove.
"""

import pytest


def _pg():
    return pytest.importorskip("pygenogrove")


def test_construct_minimal():
    """BedEntry(chrom, start, end) stores the core BED3 fields."""
    pg = _pg()
    e = pg.BedEntry("chr1", 100, 200)
    assert e.chrom == "chr1"
    assert e.start == 100
    assert e.end == 200


def test_optionals_default_to_none():
    """All optional BED4+ fields are None on a fresh entry."""
    pg = _pg()
    e = pg.BedEntry("chr1", 100, 200)
    assert e.name is None
    assert e.score is None
    assert e.strand is None
    assert e.thickness is None
    assert e.item_rgb is None
    assert e.blocks is None


def test_optional_scalar_round_trip():
    """Setting name/score/strand reads back the assigned value."""
    pg = _pg()
    e = pg.BedEntry("chr1", 100, 200)
    e.name = "gene1"
    e.score = 500
    e.strand = "+"
    assert e.name == "gene1"
    assert e.score == 500
    assert e.strand == "+"


def test_optional_cleared_with_none():
    """Assigning None clears a previously-set optional."""
    pg = _pg()
    e = pg.BedEntry("chr1", 100, 200)
    e.name = "gene1"
    e.name = None
    assert e.name is None


def test_strand_must_be_single_char():
    """strand maps to a C++ char: empty / multi-char strings raise ValueError."""
    pg = _pg()
    e = pg.BedEntry("chr1", 100, 200)
    with pytest.raises(ValueError):
        e.strand = ""
    with pytest.raises(ValueError):
        e.strand = "++"


def test_fields_are_mutable():
    """Core fields are read/write (BedEntry is a plain data carrier, not a key)."""
    pg = _pg()
    e = pg.BedEntry("chr1", 100, 200)
    e.chrom = "chr2"
    e.start = 10
    e.end = 20
    assert (e.chrom, e.start, e.end) == ("chr2", 10, 20)


def test_rgb_color():
    """RgbColor channels are ints in [0, 255] and assignable into item_rgb."""
    pg = _pg()
    c = pg.RgbColor(255, 128, 0)
    assert (c.red, c.green, c.blue) == (255, 128, 0)

    e = pg.BedEntry("chr1", 100, 200)
    e.item_rgb = pg.RgbColor(1, 2, 3)
    assert (e.item_rgb.red, e.item_rgb.green, e.item_rgb.blue) == (1, 2, 3)


def test_thick_info():
    """ThickInfo(start, end) round-trips and assigns into thickness."""
    pg = _pg()
    t = pg.ThickInfo(120, 180)
    assert t.start == 120
    assert t.end == 180

    e = pg.BedEntry("chr1", 100, 200)
    e.thickness = pg.ThickInfo(110, 190)
    assert e.thickness.start == 110
    assert e.thickness.end == 190


def test_block_info():
    """BlockInfo carries count + parallel size/start lists (list[int])."""
    pg = _pg()
    b = pg.BlockInfo(2, [10, 20], [0, 30])
    assert b.count == 2
    assert list(b.sizes) == [10, 20]
    assert list(b.starts) == [0, 30]

    e = pg.BedEntry("chr1", 100, 200)
    e.blocks = pg.BlockInfo(1, [50], [0])
    assert e.blocks.count == 1
    assert list(e.blocks.sizes) == [50]


def test_to_coordinate():
    """to_coordinate: half-open -> closed, strand from BED6 else '.', empty range raises."""
    pg = _pg()
    e = pg.BedEntry("chr1", 100, 200)
    assert e.to_coordinate() == pg.GenomicCoordinate(".", 100, 199)
    e.strand = "-"
    assert e.to_coordinate() == pg.GenomicCoordinate("-", 100, 199)
    with pytest.raises(ValueError):
        pg.BedEntry("chr1", 100, 100).to_coordinate()
    e.strand = "?"
    with pytest.raises(ValueError, match="strand"):
        e.to_coordinate()


def test_optional_substructs_are_copies():
    """A handle survives the optional being reset, and edits to it don't write back."""
    pg = _pg()
    e = pg.BedEntry("chr1", 100, 200)
    e.thickness = pg.ThickInfo(110, 190)
    e.item_rgb = pg.RgbColor(1, 2, 3)
    e.blocks = pg.BlockInfo(1, [50], [0])
    t, c, b = e.thickness, e.item_rgb, e.blocks

    t.start = 9
    assert e.thickness.start == 110

    e.thickness = e.item_rgb = e.blocks = None
    assert (t.start, t.end) == (9, 190)
    assert (c.red, c.green, c.blue) == (1, 2, 3)
    assert b.count == 1 and list(b.sizes) == [50]
    assert e.thickness is None and e.item_rgb is None and e.blocks is None

    src = pg.ThickInfo(1, 2)
    e.thickness = src
    src.start = 7
    assert e.thickness.start == 1

    with pytest.raises(TypeError):
        e.thickness = 5


def test_substruct_repr():
    pg = _pg()
    assert repr(pg.BlockInfo(2, [10, 20], [0, 30])) == "BlockInfo(count=2, sizes=[2 items])"
    assert repr(pg.ThickInfo(120, 180)) == "ThickInfo(start=120, end=180)"
    assert repr(pg.RgbColor(255, 128, 0)) == "RgbColor(255, 128, 0)"


if __name__ == "__main__":
    pytest.main([__file__, "-v"])
