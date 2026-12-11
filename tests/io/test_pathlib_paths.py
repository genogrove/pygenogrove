"""
Every path-taking call accepts a pathlib.Path as well as a str.
"""

import pathlib

import pytest


def _pg():
    return pytest.importorskip("pygenogrove")


_FILES = {
    "BedReader": ("a.bed", "chr1\t0\t10\n"),
    "GffReader": ("a.gff3", "chr1\tsrc\texon\t1\t10\t.\t+\t.\tID=e1\n"),
    "VcfReader": (
        "a.vcf",
        "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=1000>\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "chr1\t1\tv1\tA\tG\t.\tPASS\t.\n",
    ),
    "BamReader": (
        "a.sam",
        "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000\n"
        "r1\t0\tchr1\t1\t60\t4M\t*\t0\t0\tACGT\tIIII\n",
    ),
    "FastaReader": ("a.fa", ">s1\nACGT\n"),
}


@pytest.mark.parametrize("cls", sorted(_FILES))
def test_readers_take_a_path(tmp_path, cls):
    pg = _pg()
    name, content = _FILES[cls]
    path = tmp_path / name
    path.write_text(content)
    assert isinstance(path, pathlib.Path)
    assert len(list(getattr(pg, cls)(path))) == 1


def test_fasta_index_and_detector_take_a_path(tmp_path):
    pg = _pg()
    fasta = tmp_path / "genome.fa"
    fasta.write_text(">chr1\nACGTACGT\n")
    assert pg.FastaIndex(fasta).names() == ["chr1"]

    bed = tmp_path / "peaks.bed"
    bed.write_text("chr1\t0\t10\n")
    assert pg.FiletypeDetector.detect_filetype(bed) == pg.FiletypeDetector.detect_filetype(str(bed))


def test_grove_files_take_a_path(tmp_path):
    pg = _pg()
    g = pg.Grove(3)
    g.insert("chr1", pg.GenomicCoordinate(".", 1, 2))

    gg = tmp_path / "g.gg"
    g.serialize(gg)
    assert len(pg.Grove.deserialize(gg)) == 1
    hits = pg.GroveView.open(gg).intersect(pg.GenomicCoordinate(".", 1, 2))
    assert len(list(hits)) == 1

    sif = tmp_path / "g.sif"
    g.to_sif(sif)
    assert sif.exists()

    with pytest.raises(RuntimeError, match="no_such_dir"):
        g.serialize(tmp_path / "no_such_dir" / "g.gg")


def test_registry_takes_a_path(tmp_path):
    pg = _pg()
    pg.Registry.reset()
    try:
        r = pg.Registry.instance()
        r.intern("ENSG001", {"name": "BRCA2"})
        path = tmp_path / "reg.gg"
        r.serialize(path)
        r.clear()
        pg.Registry.deserialize(path)
        assert r.get(0) == {"name": "BRCA2"}
    finally:
        pg.Registry.reset()
