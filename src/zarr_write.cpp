// Writing a BPCells matrix into a zarr group, in one of two layouts:
//
// * BPCells' own layout for an unpacked matrix (the one of
//   write_matrix_hdf5(compress = FALSE)): the arrays `index`, `val`, `idxptr`,
//   `shape`, `row_names`, `col_names` and `storage_order`, and a `version`
//   attribute on the group.
// * AnnData's sparse matrix (csr_matrix / csc_matrix): the arrays `indices`
//   (32-bit), `data` and `indptr` (64-bit). Its attributes (`shape`,
//   `encoding-type`, ...) and the names (the `obs` and `var` of the AnnData
//   object) are written by the caller.
//
// This does what BPCells' StoredMatrixWriter does, with the same MatrixLoader
// interface, instead of using that class: StoredMatrixWriter is not among the
// headers BPCells installs, and a copy compiled here does not load (it needs
// code that exists only inside BPCells' library). The bit-packed layout needs
// BPCells' packing code and is not written; zarr compresses the chunks anyway.
//
// The arrays are streamed through Rcppz5's append writer, so a matrix is never
// held in memory. The loop runs on the R thread and checks for interrupts as
// it goes; the caller writes into a temporary group and removes it if this
// throws, so nothing needs cleaning up here.

#include "bpcells_check.h"

#define RCPP_EIGEN
#define EIGEN_PERMANENTLY_DISABLE_STUPID_WARNINGS

#include <BPCells/R_xptr_wrapper.h>
#include <BPCells/matrixIterators/MatrixIterator.h>
#include <BPCells/matrixIterators/StoredMatrix.h>
#include <Rcppz5/c_api.h>

#include "rcppz5_types.h"

#include <algorithm>
#include <cstdint>
#include <limits>
#include <memory>
#include <numeric>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

namespace {

    using namespace BPCells;

    void check(int status, const char * err, const std::string & what) {
        if(status != 0) {
            Rcpp::stop("could not write %s: %s", what.c_str(), err);
        }
    }

    // One numeric 1D array, written in pieces. Pieces are collected in a buffer
    // so that Rcppz5 gets large appends, whatever size the loader hands out.
    // The destructor closes the writer without finalizing it, which leaves an
    // empty array: an interrupted write never looks like a short matrix.
    template <class T> class StreamedArray {
        public:
            StreamedArray(const Rcppz5_api * api, const std::string & path, const std::string & key,
                          uint64_t chunk, const Rcppz5_write_options & options, size_t buffer_size)
                : api_(api), key_(key), capacity_(std::max<size_t>(buffer_size, 1)) {
                char err[512];
                writer_ = api_->create_writer(path.c_str(), key.c_str(), rcppz5_type<T>(), chunk, &options,
                                              err, sizeof err);
                if(writer_ == nullptr) {
                    Rcpp::stop("could not create '%s': %s", key.c_str(), err);
                }
                buffer_.reserve(capacity_);
            }
            StreamedArray(const StreamedArray &) = delete;
            StreamedArray & operator=(const StreamedArray &) = delete;
            ~StreamedArray() {
                if(writer_ != nullptr) api_->close_writer(writer_);
            }

            void push(T value) {
                buffer_.push_back(value);
                if(buffer_.size() >= capacity_) flush();
            }

            // values of another integer type are converted; the caller has checked
            // that they fit
            template <class U> void push(const U * values, size_t n) {
                for(size_t i = 0; i < n;) {
                    const size_t room = capacity_ - buffer_.size();
                    const size_t take = std::min(room, n - i);
                    if constexpr (std::is_same_v<T, U>) {
                        buffer_.insert(buffer_.end(), values + i, values + i + take);
                    } else {
                        for(size_t k = 0; k < take; k++) buffer_.push_back(static_cast<T>(values[i + k]));
                    }
                    i += take;
                    if(buffer_.size() >= capacity_) flush();
                }
            }

            // write what is left, and the final length
            void finish() {
                flush();
                char err[512];
                check(api_->finalize(writer_, err, sizeof err), err, "'" + key_ + "'");
            }

        private:
            void flush() {
                if(buffer_.empty()) return;
                char err[512];
                check(api_->append(writer_, rcppz5_type<T>(), buffer_.data(), buffer_.size(), err, sizeof err),
                      err, "'" + key_ + "'");
                buffer_.clear();
            }

            const Rcppz5_api * api_;
            std::string key_;
            size_t capacity_;
            Rcppz5_writer * writer_ = nullptr;
            std::vector<T> buffer_;
    };

    // A whole 1D array of numbers, for the small ones
    template <class T>
    void write_small(const Rcppz5_api * api, const std::string & path, const std::string & key,
                     const std::vector<T> & values, const Rcppz5_write_options & options) {
        StreamedArray<T> array(api, path, key, std::max<uint64_t>(values.size(), 1), options, values.size() + 1);
        array.push(values.data(), values.size());
        array.finish();
    }

    void write_names(const Rcppz5_api * api, const std::string & path, const std::string & key,
                     const std::vector<std::string> & names, const Rcppz5_write_options & options) {
        std::vector<const char *> values;
        values.reserve(names.size() + 1);
        for(const auto & name : names) values.push_back(name.c_str());
        values.push_back(nullptr);  // so that data() is never null for an empty vector
        char err[512];
        check(api->write_strings(path.c_str(), key.c_str(), values.data(), names.size(), 0, &options,
                                 err, sizeof err),
              err, "'" + key + "'");
    }

    struct ArrayKeys {
        const char * index;
        const char * value;
        const char * col_ptr;
    };

    // The three arrays of the matrix, column by column. `I` and `P` are the
    // types of the row indices and of the column pointers as they are stored.
    template <class T, class I, class P>
    void write_columns(const Rcppz5_api * api, MatrixLoader<T> * loader, const std::string & path,
                       const std::string & group, const ArrayKeys & keys, uint64_t chunk,
                       const Rcppz5_write_options & options, size_t buffer_size) {
        const std::string prefix = group + "/";
        char err[512];
        check(api->create_group(path.c_str(), group.c_str(), options.zarr_format, err, sizeof err), err,
              "group '" + group + "'");

        StreamedArray<I> index(api, path, prefix + keys.index, chunk, options, buffer_size);
        StreamedArray<T> value(api, path, prefix + keys.value, chunk, options, buffer_size);
        StreamedArray<P> col_ptr(api, path, prefix + keys.col_ptr, chunk, options, buffer_size);

        std::vector<uint32_t> rows;  // the entries of one column
        std::vector<T> values;
        std::vector<size_t> order;
        uint64_t written = 0;        // entries written so far
        uint32_t col = 0;            // columns that have an end in idxptr
        uint64_t since_check = 0;

        col_ptr.push(static_cast<P>(0));
        while(loader->nextCol()) {
            if(loader->currentCol() < col) {
                throw std::runtime_error("the matrix has columns out of order");
            }
            while(col < loader->currentCol()) {
                col_ptr.push(static_cast<P>(written));
                col++;
            }

            rows.clear();
            values.clear();
            while(loader->load()) {
                rows.insert(rows.end(), loader->rowData(), loader->rowData() + loader->capacity());
                values.insert(values.end(), loader->valData(), loader->valData() + loader->capacity());
            }

            // BPCells stores the entries of a column sorted by row; transforms
            // (subsetting, for one) can hand them out in another order
            if(!std::is_sorted(rows.begin(), rows.end())) {
                order.resize(rows.size());
                std::iota(order.begin(), order.end(), size_t{0});
                std::sort(order.begin(), order.end(), [&](size_t a, size_t b) { return rows[a] < rows[b]; });
                std::vector<uint32_t> sorted_rows(rows.size());
                std::vector<T> sorted_values(values.size());
                for(size_t k = 0; k < order.size(); k++) {
                    sorted_rows[k] = rows[order[k]];
                    sorted_values[k] = values[order[k]];
                }
                rows.swap(sorted_rows);
                values.swap(sorted_values);
            }

            index.push(rows.data(), rows.size());
            value.push(values.data(), values.size());
            written += rows.size();

            since_check += rows.size() + 1;
            if(since_check >= (1u << 16)) {
                since_check = 0;
                Rcpp::checkUserInterrupt();
            }
        }
        while(col < loader->cols()) {
            col_ptr.push(static_cast<P>(written));
            col++;
        }

        index.finish();
        value.finish();
        col_ptr.finish();
    }

    template <class T>
    void write_matrix(const Rcppz5_api * api, SEXP matrix, const std::string & path, const std::string & group,
                      bool row_major, bool anndata, uint64_t chunk, const Rcppz5_write_options & options,
                      size_t buffer_size) {
        std::unique_ptr<MatrixLoader<T>> loader = take_unique_xptr<MatrixLoader<T>>(matrix);
        loader->restart();

        if(anndata) {
            // AnnData and scipy store row indices as int32 (and, for a matrix with
            // more entries than that, column pointers as int64)
            if(loader->rows() > static_cast<uint32_t>(std::numeric_limits<int32_t>::max())) {
                Rcpp::stop("an AnnData matrix stores indices as 32-bit signed integers, and this matrix has %u of them",
                           loader->rows());
            }
            write_columns<T, int32_t, int64_t>(api, loader.get(), path, group, {"indices", "data", "indptr"}, chunk,
                                               options, buffer_size);
            return;
        }
        write_columns<T, uint32_t, uint64_t>(api, loader.get(), path, group, {"index", "val", "idxptr"}, chunk,
                                             options, buffer_size);

        const std::string prefix = group + "/";
        char err[512];

        // as StoredMatrixWriter does: for a row-major matrix, the shape and
        // the names are those of the transpose of the loader
        std::vector<uint32_t> shape = row_major ? std::vector<uint32_t>{loader->cols(), loader->rows()}
                                                : std::vector<uint32_t>{loader->rows(), loader->cols()};
        write_small<uint32_t>(api, path, prefix + "shape", shape, options);

        std::vector<std::string> row_names, col_names;
        for(int i = 0;; i++) {
            const char * name = loader->colNames(i);
            if(name == nullptr) break;
            col_names.push_back(name);
        }
        for(int i = 0;; i++) {
            const char * name = loader->rowNames(i);
            if(name == nullptr) break;
            row_names.push_back(name);
        }
        if(row_major) std::swap(row_names, col_names);
        write_names(api, path, prefix + "row_names", row_names, options);
        write_names(api, path, prefix + "col_names", col_names, options);
        write_names(api, path, prefix + "storage_order", {row_major ? "row" : "col"}, options);

        // last, so that a group without it is recognised as unfinished
        const std::string attributes = "{\"version\": \"" + StoredMatrix<T>::versionString(false, 2) + "\"}";
        check(api->set_attributes(path.c_str(), group.c_str(), attributes.c_str(), err, sizeof err), err,
              "the version of '" + group + "'");
    }

}

// Write the matrix behind the loader pointer `matrix` (which this takes over)
// into the zarr group `group` of the store `path`. `type` is one of
// "uint32_t", "float", "double". `row_major` is the `transpose` flag of the
// IterableMatrix the loader came from. `anndata` selects AnnData's arrays
// instead of BPCells' layout, and then writes nothing but the three arrays of
// the sparse matrix. `codec` "" and `level` 0 are the defaults of Rcppz5.
// [[Rcpp::export]]
void zarr_write_matrix_cpp(SEXP matrix, std::string path, std::string group, std::string type,
                           bool row_major, bool anndata, double chunk, std::string codec, int level,
                           int zarr_format, double buffer_size) {
    const Rcppz5_api * api = Rcppz5_load_api();
    if(api == nullptr) {
        Rcpp::stop("the installed Rcppz5 is older than this BPCellsZarr needs");
    }
    if(!(chunk >= 1 && chunk <= 4294967295.0)) {
        Rcpp::stop("`chunk_size` must be between 1 and 2^32 - 1");
    }
    if(!(buffer_size >= 1 && buffer_size <= 4294967295.0)) {
        Rcpp::stop("`buffer_size` must be between 1 and 2^32 - 1");
    }
    if(zarr_format != 2 && zarr_format != 3) {
        Rcpp::stop("`zarr_format` must be 2 or 3");
    }

    Rcppz5_write_options options = {};
    options.size = sizeof options;
    options.zarr_format = zarr_format;
    options.codec = codec.c_str();
    options.level = level;
    options.overwrite = 0;

    const uint64_t chunk_size = static_cast<uint64_t>(chunk);
    const size_t buffer = static_cast<size_t>(buffer_size);
    if(type == "uint32_t") return write_matrix<uint32_t>(api, matrix, path, group, row_major, anndata, chunk_size, options, buffer);
    if(type == "float")    return write_matrix<float>(api, matrix, path, group, row_major, anndata, chunk_size, options, buffer);
    if(type == "double")   return write_matrix<double>(api, matrix, path, group, row_major, anndata, chunk_size, options, buffer);
    Rcpp::stop("cannot write a matrix of type '%s' (BPCells writes uint32_t, float and double)", type.c_str());
}
