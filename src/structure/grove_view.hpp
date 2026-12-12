/*
 * Binding for ggs::grove_view<KeyT, DataT, EdgeT> — a read-only, *partial*
 * reader over a serialized (format 0.4) grove. Mirrors genogrove
 * structure/grove/grove_view.hpp. Where Grove.deserialize() eagerly loads every
 * block, a GroveView pages in only the blocks a query walks (cached, no
 * eviction) — query a large on-disk .gg without loading it whole.
 *
 * One template instantiated per concrete type tuple from bindings.cpp, producing
 * a distinct Python class each time (GroveView = grove_view<genomic_coordinate,
 * json_value, json_value>, BedGroveView = grove_view<genomic_coordinate,
 * bed_entry>, …). It reuses the Key / QueryResult classes already registered by
 * the matching bind_grove<KeyT, DataT, EdgeT>, so it registers nothing new.
 *
 * The surface is query-only: open / intersect / flanking / get_neighbors /
 * get_in_neighbors / out_degree / in_degree (plus, when the edge type is
 * non-void, get_edges / get_edge_list / get_neighbors_if and their incoming-edge
 * mirrors get_in_edges / get_in_edge_list / get_in_neighbors_if to read edge
 * payloads), the get_order / get_index_names directory accessors, and the
 * blocks_loaded / block_count partial-load counters. There is no insert or
 * serialize — a view never mutates the grove.
 */
#pragma once

#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
#include <pybind11/stl/filesystem.h>

#include <functional>
#include <memory>
#include <string>
#include <string_view>
#include <type_traits>

#include <genogrove/data_type/key.hpp>
#include <genogrove/structure/grove/grove_view.hpp>

#include "../data_type/key_list.hpp"
#include "../data_type/query_result.hpp"

namespace py = pybind11;
namespace ggs = genogrove::structure;
namespace gdt = genogrove::data_type;

template <typename KeyT, typename DataT, typename EdgeT = void>
void bind_grove_view(py::module_& m, const char* view_name) {
    using view_t = ggs::grove_view<KeyT, DataT, EdgeT>;
    using key_t = gdt::key<KeyT, DataT>;

    auto cls = py::class_<view_t>(m, view_name, R"pbdoc(
        A read-only, partial reader over a serialized (format 0.4) .gg grove.

        Unlike Grove.deserialize(), which loads the whole grove into memory, a
        GroveView reads only the block directory up front, then pages in
        individual blocks on demand as a query descends the tree — and caches
        them for the view's lifetime (no eviction). Use it to query a large
        on-disk index without loading it whole.

        Query-only: it has no insert() or serialize(). Not thread-safe (a query
        mutates the block cache). The Keys it returns point into the view's own
        storage and are valid only while the GroveView is alive.

        Create one with GroveView.open(path); a file written by Grove.serialize()
        is read directly (data_offset=0).
    )pbdoc")
        .def("__repr__",
             [view_name](const view_t& v) {
                 return std::string(view_name) + "(blocks_loaded=" +
                        std::to_string(v.blocks_loaded()) + ", block_count=" +
                        std::to_string(v.block_count()) + ")";
             })
        .def("__str__",
             [view_name](const view_t& v) {
                 return std::string(view_name) + "(block_count=" +
                        std::to_string(v.block_count()) + ")";
             })
        // Non-copyable AND non-movable (owns the file handle + a z_stream), so
        // there is no py::init: open() is the only entry point. The prvalue it
        // returns direct-initializes the heap object via guaranteed copy elision
        // (no move ctor needed), and pybind's default unique_ptr holder adopts
        // it.
        .def_static(
            "open",
            [](const std::filesystem::path& path, std::streamoff data_offset) {
                return std::unique_ptr<view_t>(
                    new view_t(view_t::open(path.string(), data_offset)));
            },
            py::arg("path"), py::arg("data_offset") = 0,
            py::call_guard<py::gil_scoped_release>(),
            R"pbdoc(
                open(path, data_offset=0) -> GroveView

                Open a serialized grove for partial reading. `path` is a file
                written by Grove.serialize() (a bare grove stream; data_offset=0).
                Pass a non-zero data_offset only for a .gg embedded after a
                leading header (e.g. a genogrove CLI index). Raises RuntimeError
                if the file cannot be opened, the magic is wrong, the file's key
                type does not match this view class, the source is not seekable,
                or the directory is malformed.
            )pbdoc")

        // keep_alive<0, 1>: the returned QueryResult (and the Keys it yields)
        // point into the view's block cache, so the view must outlive the
        // result. No call_guard — a query pages in blocks (mutating the cache)
        // and the view is not thread-safe, so the GIL stays held.
        .def(
            "intersect",
            [](view_t& v, const KeyT& query) { return v.intersect(query); },
            py::arg("query"), py::keep_alive<0, 1>(),
            R"pbdoc(
                Find all intervals overlapping the query across all indices,
                loading only the blocks the search touches.
            )pbdoc")
        .def(
            "intersect",
            [](view_t& v, const KeyT& query, std::string_view index) {
                return v.intersect(query, index);
            },
            py::arg("query"), py::arg("index"), py::keep_alive<0, 1>(),
            R"pbdoc(
                Find all intervals overlapping the query within a single index,
                loading only the blocks on the descent path and overlapping
                leaves.
            )pbdoc")

        .def(
            "get_neighbors",
            [](py::object self, key_t* source) {
                // Pin each Key to the view so an extracted neighbor can't dangle
                // after the list is dropped. Loads each target's
                // block on demand (the cross-chromosome hop).
                return pinned_key_list(
                    self.cast<view_t&>().get_neighbors(source), self);
            },
            py::arg("source").none(false),
            R"pbdoc(
                Return the target Keys directly reachable from source via graph
                edges, paging in each target's block on demand. `source` must be a
                Key this GroveView produced (via intersect() or a prior
                get_neighbors()). The returned Keys are valid only while the view
                is alive. Raises TypeError if source is None.
            )pbdoc")

        .def(
            "get_in_neighbors",
            [](py::object self, key_t* target) {
                // Pin each Key to the view so an extracted neighbor can't dangle
                // after the list is dropped. Loads each source's
                // block on demand, exactly like get_neighbors.
                return pinned_key_list(
                    self.cast<view_t&>().get_in_neighbors(target), self);
            },
            py::arg("target").none(false),
            R"pbdoc(
                Return the source Keys with an edge pointing at target (the
                reverse of get_neighbors), paging in each source's block on
                demand. `target` must be a Key this GroveView produced. The
                returned Keys are valid only while the view is alive. Raises
                TypeError if target is None.
            )pbdoc")

        .def("out_degree",
             [](const view_t& v, const key_t* source) {
                 return v.out_degree(source);
             },
             py::arg("source").none(false),
             "Number of outgoing edges from source — a bucket-size lookup, no "
             "additional block loads.")
        .def("in_degree",
             [](const view_t& v, const key_t* target) {
                 return v.in_degree(target);
             },
             py::arg("target").none(false),
             "Number of incoming edges to target — a bucket-size lookup, no "
             "additional block loads.")

        // ---- Flanking (nearest non-overlapping neighbours) ----
        // Same result as the eager Grove.flanking(), but pages in only the
        // blocks on the descent path. keep_alive<0, 1>: the
        // returned FlankingResult (and its Keys) point into the view's block
        // cache, so the view must outlive it. No call_guard — paging mutates the
        // cache and the view is not thread-safe, so the GIL stays held.
        .def(
            "flanking",
            [](view_t& v, const KeyT& query, std::string_view index) {
                return v.flanking(query, index);
            },
            py::arg("query"), py::arg("index"), py::keep_alive<0, 1>(),
            R"pbdoc(
                Find the nearest non-overlapping keys on either side of the query
                within an index (the predecessor and successor), loading only the
                blocks on the descent path.

                Returns a FlankingResult with `.predecessor` / `.successor`, each
                a Key or None — identical to what the eager Grove.flanking() would
                return. Keys that overlap the query are excluded; for nested
                intervals the predecessor is the one with the largest end
                (smallest gap), not the sort-order maximum.
            )pbdoc")
        .def(
            "flanking",
            [](view_t& v, const KeyT& query, std::string_view index,
               std::function<bool(const KeyT&, const KeyT&)> is_compatible) {
                // The predicate calls back into Python, so the GIL must be held
                // for the whole query — do NOT release it here.
                return v.flanking(query, index, std::move(is_compatible));
            },
            py::arg("query"), py::arg("index"), py::arg("is_compatible"),
            py::keep_alive<0, 1>(),
            R"pbdoc(
                flanking(query, index, is_compatible) -> FlankingResult

                Predicate-filtered flanking: like flanking(query, index), but only
                candidate keys for which `is_compatible(candidate, query)` returns
                True are considered as neighbours. `candidate` and `query` are key
                values (e.g. GenomicCoordinate), not Keys. Mirrors Grove.flanking's
                predicate overload — the canonical use is same-strand neighbours:

                    view.flanking(q, "chr1",
                                  lambda cand, q: cand.strand == q.strand)

                Internal-node pruning ignores the predicate (subtrees are still
                paged in and filtered at the leaves). Exceptions raised by the
                predicate propagate out.
            )pbdoc")

        .def("blocks_loaded", &view_t::blocks_loaded,
             "Number of blocks paged in so far — proof a query loaded only part "
             "of the file (compare with block_count()).")
        .def("block_count", &view_t::block_count,
             "Total number of blocks in the serialized grove (0 for an empty "
             "grove).")
        .def("get_order", &view_t::get_order,
             "The B+ tree order the .gg was built with (mirrors "
             "Grove.get_order()). Read from the directory already in memory.")
        .def("get_index_names", &view_t::get_index_names,
             R"pbdoc(
                get_index_names() -> list[str]

                Names of every index (e.g. chromosome) in the .gg, in unspecified
                order — what intersect(query) / flanking can run against. Reads
                nothing extra (the directory is already loaded by open()).
            )pbdoc");

    // ---- Labelled-edge reads (only when the edge type is non-void; on the
    //      universal GroveView the metadata is any JSON-serializable value).
    //      Mirrors the same methods on the mutable Grove, but query-only: a view
    //      surfaces edge payloads paged in with each source's block, without a
    //      full deserialize. ----
    if constexpr (!std::is_void_v<EdgeT>) {
        cls.def(
            "get_edges",
            [](const view_t& v, const key_t* source) {
                return v.get_edges(source);
            },
            py::arg("source").none(false),
            R"pbdoc(
                get_edges(source) -> list

                The metadata payloads of all outgoing edges from source, in edge
                order (parallel to get_neighbors(source)), read from the block
                already paged in for source. Edges added without a payload yield
                None. Returns an empty list if source has no recorded edges.
            )pbdoc");
        cls.def(
            "get_in_edges",
            [](const view_t& v, const key_t* target) {
                return v.get_in_edges(target);
            },
            py::arg("target").none(false),
            R"pbdoc(
                get_in_edges(target) -> list

                The metadata payloads of all incoming edges to target, in edge
                order (parallel to get_in_neighbors(target)), read from the
                block already paged in for target. Edges added without a
                payload yield None. Returns an empty list if target has no
                recorded incoming edges.
            )pbdoc");
        cls.def(
            "get_edge_list",
            [](py::object self, key_t* source) {
                // Mirrors Grove.get_edge_list, but the view returns (target,
                // metadata) pairs (.first/.second) and resolves each target's
                // block on demand — so a null source throws (like get_neighbors),
                // unlike the metadata-only get_edges. Pin each target Key to the
                // view so it can't dangle after the list is dropped.
                py::list out;
                for (auto& e : self.cast<view_t&>().get_edge_list(source)) {
                    out.append(py::make_tuple(
                        py::cast(e.first,
                                 py::return_value_policy::reference_internal,
                                 self),
                        py::cast(e.second)));
                }
                return out;
            },
            py::arg("source").none(false),
            R"pbdoc(
                get_edge_list(source) -> list[tuple[Key, object]]

                The outgoing edges from source as (target Key, metadata) pairs —
                the zip of get_neighbors(source) and get_edges(source) — paging in
                each target's block on demand. Edges added without a payload yield
                None metadata. Each returned Key keeps this GroveView alive. Raises
                TypeError if source is None.
            )pbdoc");
        cls.def(
            "get_in_edge_list",
            [](py::object self, key_t* target) {
                // Mirrors get_edge_list, but walks incoming edges: resolves
                // each source's block on demand, so a null target throws
                // (like get_in_neighbors), unlike the metadata-only
                // get_in_edges. Pin each source Key to the view so it can't
                // dangle after the list is dropped.
                py::list out;
                for (auto& e : self.cast<view_t&>().get_in_edge_list(target)) {
                    out.append(py::make_tuple(
                        py::cast(e.first,
                                 py::return_value_policy::reference_internal,
                                 self),
                        py::cast(e.second)));
                }
                return out;
            },
            py::arg("target").none(false),
            R"pbdoc(
                get_in_edge_list(target) -> list[tuple[Key, object]]

                The incoming edges to target as (source Key, metadata) pairs —
                the zip of get_in_neighbors(target) and get_in_edges(target) —
                paging in each source's block on demand. Edges added without a
                payload yield None metadata. Each returned Key keeps this
                GroveView alive. Raises TypeError if target is None.
            )pbdoc");
        cls.def(
            "get_neighbors_if",
            [](py::object self, key_t* source,
               std::function<bool(const EdgeT&)> predicate) {
                // The predicate calls back into Python — keep the GIL held. Pin
                // each Key to the view so an extracted neighbor can't dangle
                // after the list is dropped. Resolves each surviving
                // target's block on demand, like get_neighbors.
                return pinned_key_list(
                    self.cast<view_t&>().get_neighbors_if(source,
                                                          std::move(predicate)),
                    self);
            },
            py::arg("source").none(false), py::arg("predicate"),
            R"pbdoc(
                get_neighbors_if(source, predicate) -> list[Key]

                Target Keys of the outgoing edges from source whose edge metadata
                satisfies predicate(metadata), paging in each surviving target's
                block on demand. The predicate receives the decoded payload. The
                returned Keys are valid only while the GroveView is alive. Raises
                TypeError if source is None.
            )pbdoc");
        cls.def(
            "get_in_neighbors_if",
            [](py::object self, key_t* target,
               std::function<bool(const EdgeT&)> predicate) {
                // The predicate calls back into Python — keep the GIL held. Pin
                // each Key to the view so an extracted neighbor can't dangle
                // after the list is dropped. Resolves each surviving
                // source's block on demand, like get_in_neighbors.
                return pinned_key_list(
                    self.cast<view_t&>().get_in_neighbors_if(target,
                                                             std::move(predicate)),
                    self);
            },
            py::arg("target").none(false), py::arg("predicate"),
            R"pbdoc(
                get_in_neighbors_if(target, predicate) -> list[Key]

                Source Keys of the incoming edges to target whose edge metadata
                satisfies predicate(metadata), paging in each surviving source's
                block on demand. The predicate receives the decoded payload. The
                returned Keys are valid only while the GroveView is alive. Raises
                TypeError if target is None.
            )pbdoc");
    }
}
