"""
One reader shared by several threads, for the readers other than BedReader
(see test_bed_reader.py::test_concurrent_next_raises).
"""

import threading
import time

import pytest


def _pg():
    return pytest.importorskip("pygenogrove")


N = 2000

# class -> (file name, header, record line, field that identifies a record)
_READERS = {
    "BamReader": (
        "reads.sam",
        "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:100000\n",
        "r{j}\t0\tchr1\t{pos}\t60\t4M\t*\t0\t0\tACGT\tIIII\n",
        "qname",
    ),
    "VcfReader": (
        "calls.vcf",
        "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=100000>\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
        "chr1\t{pos}\tr{j}\tA\tG\t.\tPASS\t.\n",
        "id",
    ),
    "GffReader": (
        "a.gff3",
        "",
        "r{j}\tsrc\texon\t{pos}\t{pos}\t.\t+\t.\tID=e{j}\n",
        "seqid",
    ),
    "FastaReader": ("x.fa", "", ">r{j}\nACGT\n", "name"),
}


@pytest.mark.parametrize("cls", sorted(_READERS))
def test_shared_reader_yields_each_record_once(tmp_path, cls):
    """No record is lost or duplicated. Whether calls overlap depends on
    scheduling; the overlap is forced in
    test_fasta_reader.py::test_getter_during_read_raises."""
    pg = _pg()
    name, header, line, field = _READERS[cls]
    path = tmp_path / name
    path.write_text(header + "".join(line.format(j=j, pos=j + 1) for j in range(N)))
    reader = getattr(pg, cls)(str(path))
    seen, errors, lock = [], [], threading.Lock()

    def worker():
        try:
            while True:
                try:
                    entry = next(reader)
                except RuntimeError as exc:
                    assert "concurrently" in str(exc)
                    time.sleep(0)  # yield the GIL so the reading thread can finish
                    continue
                except StopIteration:
                    return
                with lock:
                    seen.append(getattr(entry, field))
        except BaseException as exc:  # a thread exception would otherwise only warn
            errors.append(exc)

    # daemon: a reader stuck in next() must not hang the run at exit
    threads = [threading.Thread(target=worker, daemon=True) for _ in range(4)]
    for t in threads:
        t.start()
    for t in threads:
        t.join(timeout=120)
    assert not any(t.is_alive() for t in threads)
    assert not errors
    assert sorted(seen) == sorted(f"r{j}" for j in range(N))
