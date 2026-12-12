"""
copy.copy, copy.deepcopy and pickle for the key value types.
"""

import copy
import pickle

import pytest


def _pg():
    return pytest.importorskip("pygenogrove")


_VALUES = {
    "GenomicCoordinate": lambda pg: pg.GenomicCoordinate("-", 5, 9),
    "GenomicCoordinate()": lambda pg: pg.GenomicCoordinate(),
    "Numeric": lambda pg: pg.Numeric(-7),
    "Numeric()": lambda pg: pg.Numeric(),
    "Kmer": lambda pg: pg.Kmer("ACGT"),
    "Kmer()": lambda pg: pg.Kmer(),
}

_DUPLICATE = {
    "copy": copy.copy,
    "deepcopy": copy.deepcopy,
    "pickle": lambda v: pickle.loads(pickle.dumps(v)),
}


@pytest.mark.parametrize("how", sorted(_DUPLICATE))
@pytest.mark.parametrize("name", sorted(_VALUES))
def test_duplicate_is_equal_and_distinct(name, how):
    value = _VALUES[name](_pg())
    dup = _DUPLICATE[how](value)
    assert type(dup) is type(value)
    assert dup is not value
    assert dup == value
    assert hash(dup) == hash(value)
    assert str(dup) == str(value)


def test_copy_is_independent():
    pg = _pg()
    a = pg.GenomicCoordinate("+", 1, 2)
    b = copy.copy(a)
    b.set_range(10, 20)
    assert (a.start, a.end) == (1, 2)

    n = pg.Numeric(1)
    m = copy.deepcopy(n)
    m.set_value(2)
    assert n.value == 1
