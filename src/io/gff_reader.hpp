/*
 * Bindings for the GFF/GTF value types defined in genogrove io/gff_reader.hpp:
 * the gff_entry record, its detected gff_format, and the GTF helper accessors.
 *
 * Exposed so a data-carrying grove (grove<genomic_coordinate, gff_entry>) can
 * store, query, and serialize GFF/GTF records. The gff_reader file iterator is
 * bound below.
 *
 * NOTE: <genogrove/io/gff_reader.hpp> transitively pulls in <htslib/bgzf.h>,
 * but htslib is already a transitive build dependency.
 */
#pragma once

#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
#include <pybind11/stl/filesystem.h>

#include <map>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include <genogrove/io/gff_reader.hpp>

#include "entry_interval.hpp"
#include "reader_guard.hpp"

namespace py = pybind11;
namespace gio = genogrove::io;

inline void bind_gff_entry(py::module_& m) {
    py::enum_<gio::gff_format>(m, "GffFormat",
        "The format of a GFF record, auto-detected during parsing.")
        .value("GFF3", gio::gff_format::GFF3, "GFF3 (key=value attributes)")
        .value("GTF", gio::gff_format::GTF, "GTF/GTF2 (key \"value\" attributes)")
        .value("UNKNOWN", gio::gff_format::UNKNOWN, "Format not yet determined");

    py::class_<gio::gff_entry>(m, "GffEntry", R"pbdoc(
        A single GFF3/GTF record (one line of a GFF file).

        Coordinates are GFF-native: 1-based, both endpoints inclusive. This is
        distinct from both `GenomicCoordinate` (0-based closed) and `BedEntry` (0-based
        half-open), so convert deliberately when building the grove key.
        Optional columns are None when absent ('.').

        Parameters
        ----------
        seqid : str
            Sequence/chromosome name (column 1).
        start : int
            1-based inclusive start (column 4).
        end : int
            1-based inclusive end (column 5).
        type : str
            Feature type, e.g. "gene", "exon", "CDS" (column 3).
    )pbdoc")
        .def(py::init<>())
        .def(py::init<std::string, size_t, size_t, std::string>(),
             py::arg("seqid"), py::arg("start"), py::arg("end"), py::arg("type"))
        .def_readwrite("seqid", &gio::gff_entry::seqid,
                       "Sequence/chromosome name (column 1)")
        .def_readwrite("source", &gio::gff_entry::source,
                       "Source of the feature (column 2)")
        .def_readwrite("type", &gio::gff_entry::type,
                       "Feature type, e.g. gene/exon/CDS (column 3)")
        .def_readwrite("start", &gio::gff_entry::start,
                       "1-based inclusive start (column 4)")
        .def_readwrite("end", &gio::gff_entry::end,
                       "1-based inclusive end (column 5)")
        .def_readwrite("score", &gio::gff_entry::score,
                       "Optional[float] score (column 6)")
        .def_readwrite("strand", &gio::gff_entry::strand,
                       "Optional[str] strand — a single character ('+', '-', "
                       "'.', '?'); assigning an empty or multi-character string "
                       "raises ValueError, None clears it (column 7)")
        .def_readwrite("phase", &gio::gff_entry::phase,
                       "Optional[int] CDS phase (0, 1, or 2; column 8)")
        .def_property("attributes",
            [](const gio::gff_entry& e) {
                std::map<std::string, std::vector<std::string>> out;
                e.attributes.for_each([&out](std::string_view name, std::string_view value) {
                    out[std::string(name)].emplace_back(value);
                });
                return out;
            },
            [](gio::gff_entry& e, const std::map<std::string, std::vector<std::string>>& attrs) {
                gio::gff_attributes built;
                try {
                    for (const auto& [name, values] : attrs) {
                        // add() checks the name only when there is a value
                        if (name.find('\0') != std::string::npos) {
                            throw std::runtime_error(
                                "gff_attributes: a name or a value contains a NUL character");
                        }
                        for (const auto& value : values) built.add(name, value);
                    }
                } catch (const std::runtime_error& err) {
                    throw py::value_error(err.what());
                }
                e.attributes = std::move(built);
            },
            "dict[str, list[str]] of column-9 attributes; a repeated key "
            "(GTF `tag`) keeps every value in file order "
            "(assigned/returned by copy). A key with an empty list is dropped; "
            "a NUL character in a key or value raises ValueError.")
        .def_readwrite("format", &gio::gff_entry::format,
                       "GffFormat detected for this record")
        .def("is_gtf", &gio::gff_entry::is_gtf,
             "True if this record was parsed as GTF.")
        .def("is_gff3", &gio::gff_entry::is_gff3,
             "True if this record was parsed as GFF3.")
        .def("get_attributes", &gio::gff_entry::get_attributes, py::arg("key"),
             "list[str] of every value of a column-9 attribute in file order "
             "(empty if absent).")
        .def("get_gene_id", &gio::gff_entry::get_gene_id,
             "GTF `gene_id` attribute (first value), or None. GFF3 falls back to a gene's "
             "`ID` or a transcript's single `Parent`.")
        .def("get_transcript_id", &gio::gff_entry::get_transcript_id,
             "GTF `transcript_id` attribute, or None. GFF3 falls back to the "
             "single `Parent` of an exon/CDS/UTR feature (None if it has "
             "several; see get_parent_ids).")
        .def("get_parent_ids", &gio::gff_entry::get_parent_ids,
             "list[str] of the comma-separated GFF3 `Parent` ids (empty if "
             "absent).")
        .def("get_exon_number", &gio::gff_entry::get_exon_number,
             "GTF `exon_number` attribute as int, or None.")
        .def("get_gene_name", &gio::gff_entry::get_gene_name,
             "GTF `gene_name` attribute, or None.")
        .def("get_gene_biotype", &gio::gff_entry::get_gene_biotype,
             "GTF `gene_biotype`/`gene_type` attribute, or None.")
        .def("to_coordinate",
             [](const gio::gff_entry& e) { return genomic_coordinate_from_entry(e); },
             R"pbdoc(
                 Derive the GenomicCoordinate key (strand from column 7, '?' or
                 unset -> '.'; 1-based inclusive [start, end] -> 0-based closed
                 [start-1, end-1]). Raises ValueError if start < 1 or end < start.
             )pbdoc")
        .def("__repr__", [](const gio::gff_entry& e) {
            return "GffEntry(seqid='" + e.seqid + "', start=" +
                   std::to_string(e.start) + ", end=" + std::to_string(e.end) +
                   ", type='" + e.type + "')";
        });
}

inline void bind_gff_reader(py::module_& m) {
    // GffEntry must already be registered (bind_gff_entry) — GffReader yields it.
    using gff_reader_t = guarded_reader<gio::gff_reader>;
    py::class_<gff_reader_t>(m, "GffReader", R"pbdoc(
        A single-pass iterator over the records of a GFF3/GTF file.

        Iterate it directly to get GffEntry objects::

            for entry in pygenogrove.GffReader("genes.gff3"):
                ...

        The GFF3 vs GTF format is auto-detected per record (see GffEntry.format).
        Plain and BGZF/gzip-compressed (`.gz`) files are both accepted. The reader
        owns an htslib file handle and is single-pass.

        Not thread-safe — drive one reader per thread. Calling `__next__`,
        `get_current_line`, or `get_error_message` from another thread while
        `__next__` is in flight raises RuntimeError rather than racing.

        Parameters
        ----------
        path : str or os.PathLike
            Path to the GFF/GTF file. A missing/unreadable file raises an exception.
        skip_invalid_lines : bool, optional
            Controls handling of malformed records *after the first*. If False
            (default) such a line raises RuntimeError mid-iteration; if True it
            is skipped silently. NOTE: the first data record is validated when
            the reader is constructed, so a malformed first record raises
            immediately at construction regardless of this flag.
        validate_gtf : bool, optional
            If True, validate the mandatory GTF2 attributes (gene_id, transcript_id).
        region : str, optional
            A tabix region string ("chr", "chr:start-end") in tabix query
            coordinates (1-based, inclusive). When set, only records overlapping
            the region are yielded; requires a bgzip-compressed, tabix-indexed
            file. Empty (default) streams the whole file.
    )pbdoc")
        .def(py::init([](const std::filesystem::path& path, bool skip_invalid_lines,
                         bool validate_gtf, const std::string& region) {
                 gio::gff_reader_options opts;
                 opts.skip_invalid_lines = skip_invalid_lines;
                 opts.validate_gtf = validate_gtf;
                 opts.region = region;
                 return std::make_unique<gff_reader_t>(path, opts);
             }),
             py::arg("path"), py::arg("skip_invalid_lines") = false,
             py::arg("validate_gtf") = false, py::arg("region") = "")
        .def("__iter__", [](gff_reader_t& r) -> gff_reader_t& { return r; })
        .def("__next__", [](gff_reader_t& r) {
            return read_next_guarded<gio::gff_reader, gio::gff_entry>(r, "GffReader");
        })
        .def("get_error_message", [](const gff_reader_t& r) {
            return guarded_getter(r, "GffReader", "get_error_message",
                                  &gio::gff_reader::get_error_message);
        }, "Error message from the most recent read; empty on clean EOF.")
        .def("get_current_line", [](const gff_reader_t& r) {
            return guarded_getter(r, "GffReader", "get_current_line",
                                  &gio::gff_reader::get_current_line);
        }, "1-based physical line number consumed so far (comments/blanks "
           "count); 0 before the first read.")
        .def("__repr__", [](const gff_reader_t& r) {
            return "GffReader(line=" + std::to_string(guarded_getter(
                r, "GffReader", "__repr__", &gio::gff_reader::get_current_line)) + ")";
        });
}