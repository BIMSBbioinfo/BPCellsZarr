// Zarr arrays, read through Rcppz5, as the readers BPCells builds a matrix
// from. BPCells' own classes (BulkNumReader, NumReader, StoredMatrix) come from
// the headers it installs (LinkingTo: BPCells); Rcppz5 is reached through its
// plain-C header, so no z5 and no codec libraries are compiled here.

#include "bpcells_check.h"

#define RCPP_EIGEN
#define EIGEN_PERMANENTLY_DISABLE_STUPID_WARNINGS

#include <BPCells/R_xptr_wrapper.h>
#include <BPCells/arrayIO/array_interfaces.h>
#include <BPCells/matrixIterators/StoredMatrix.h>
#include <Rcppz5/c_api.h>

#include "rcppz5_types.h"

#include <algorithm>
#include <memory>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

namespace {

    using namespace BPCells;

    // One 1D zarr array being streamed: BPCells' size() / seek() / load() on top
    // of Rcppz5's open-once, read-a-region interface. It owns the array handle.
    template <class T> class ZarrReader final : public BulkNumReader<T> {
        public:
            ZarrReader(const Rcppz5_api * api, Rcppz5_array * array) : api_(api), array_(array) {}
            ZarrReader(const ZarrReader &) = delete;
            ZarrReader & operator=(const ZarrReader &) = delete;
            ~ZarrReader() override {api_->close(array_);}

            uint64_t size() const override {return size_;}

            void seek(uint64_t pos) override {pos_ = pos;}

            // BPCells never asks for more than remain; load what is there
            uint64_t load(T * out, uint64_t count) override {
                const uint64_t n = pos_ < size_ ? std::min(count, size_ - pos_) : 0;
                if(n > 0) {
                    char err[512];
                    uint64_t offset = pos_, region = n;
                    if(api_->read(array_, &offset, &region, rcppz5_type<T>(), out, err, sizeof err) != 0) {
                        throw std::runtime_error(err);
                    }
                }
                pos_ += n;
                return n;
            }

            // Check what was opened and read its length
            void init(const std::string & key) {
                if(api_->ndim(array_) != 1) {
                    Rcpp::stop("'%s' must be a 1D array, it has %d dimensions", key.c_str(),
                               static_cast<int>(api_->ndim(array_)));
                }
                if(api_->dtype(array_) == RCPPZ5_TYPE_UNSUPPORTED) {
                    Rcpp::stop("'%s' does not hold numbers", key.c_str());
                }
                api_->shape(array_, &size_, 1);
            }

        private:
            const Rcppz5_api * api_;
            Rcppz5_array * array_;
            uint64_t size_ = 0;
            uint64_t pos_ = 0;
    };

    template <class T>
    std::unique_ptr<ZarrReader<T>> open_reader(const Rcppz5_api * api, const std::string & path,
                                               const std::string & key) {
        char err[512];
        Rcppz5_array * array = api->open(path.c_str(), key.c_str(), err, sizeof err);
        if(array == nullptr) {
            Rcpp::stop("%s", err);
        }
        // the reader owns the array from here on, also if the checks fail
        std::unique_ptr<ZarrReader<T>> reader(new ZarrReader<T>(api, array));
        reader->init(key);
        return reader;
    }

    // Names, copied here on the main thread: BPCells reads them later from
    // another thread, where R must not be used (not even to read a character
    // vector that R converts lazily).
    class NamesReader final : public StringReader {
        public:
            NamesReader(SEXP names, const char * what) {
                if(Rf_isNull(names)) return;
                if(TYPEOF(names) != STRSXP) {
                    Rcpp::stop("%s must be a character vector or NULL", what);
                }
                names_.reserve(Rf_xlength(names));
                for(R_xlen_t i = 0; i < Rf_xlength(names); i++) {
                    names_.push_back(CHAR(STRING_ELT(names, i)));
                }
            }
            // BPCells reads names until get() returns NULL
            const char * get(uint64_t i) override {return i < names_.size() ? names_[i].c_str() : nullptr;}
            uint64_t size() override {return names_.size();}

        private:
            std::vector<std::string> names_;
    };

    // The three arrays of a column-major sparse matrix: AnnData calls them
    // `indices`, `data` and `indptr`, BPCells' own layout `index`, `val` and `idxptr`
    struct ArrayNames {
        std::string index, value, col_ptr;
    };

    template <class T>
    SEXP build_loader(const Rcppz5_api * z5, const std::string & path, const std::string & prefix,
                      const ArrayNames & names, uint32_t row_count, SEXP row_names, SEXP col_names,
                      uint32_t buffer_size, uint32_t read_size) {
        auto index = open_reader<uint32_t>(z5, path, prefix + names.index);
        auto value = open_reader<T>(z5, path, prefix + names.value);
        auto col_ptr = open_reader<uint64_t>(z5, path, prefix + names.col_ptr);
        if(index->size() != value->size()) {
            Rcpp::stop("'%s%s' and '%s%s' have different lengths (%.0f and %.0f)", prefix.c_str(),
                       names.index.c_str(), prefix.c_str(), names.value.c_str(),
                       static_cast<double>(index->size()), static_cast<double>(value->size()));
        }
        if(col_ptr->size() == 0) {
            Rcpp::stop("'%s%s' is empty", prefix.c_str(), names.col_ptr.c_str());
        }

        auto rn = std::make_unique<NamesReader>(row_names, "row names");
        auto cn = std::make_unique<NamesReader>(col_names, "column names");
        if(rn->size() != 0 && rn->size() != row_count) {
            Rcpp::stop("the row names must be empty or have one entry per row");
        }
        if(cn->size() != 0 && cn->size() != col_ptr->size() - 1) {
            Rcpp::stop("the column names must be empty or have one entry per column");
        }

        std::unique_ptr<MatrixLoader<T>> loader = std::make_unique<StoredMatrix<T>>(
            NumReader<uint32_t>(std::move(index), buffer_size, read_size),
            NumReader<T>(std::move(value), buffer_size, read_size),
            NumReader<uint64_t>(std::move(col_ptr), buffer_size, read_size),
            row_count, std::move(rn), std::move(cn));
        return unique_xptr<MatrixLoader<T>>(std::move(loader));
    }

}

// A BPCells matrix loader over the arrays `index_array`, `value_array` and
// `ptr_array` of the CSC sparse matrix stored in group `group` of the zarr
// store `path`. `type` is one of "uint32_t", "uint64_t", "float", "double".
// `row_names` and `col_names` have the orientation of the CSC matrix: a
// character vector, or NULL for none.
// [[Rcpp::export]]
SEXP zarr_csc_loader_cpp(std::string path, std::string group, std::string type,
                         double row_count, SEXP row_names, SEXP col_names,
                         double buffer_size, double read_size,
                         std::string index_array, std::string value_array, std::string ptr_array) {
    const Rcppz5_api * z5 = Rcppz5_load_api();
    if(z5 == nullptr) {
        Rcpp::stop("the installed Rcppz5 is older than this BPCellsZarr needs");
    }
    if(row_count < 0 || row_count > 4294967295.0) {
        Rcpp::stop("the matrix has too many rows for BPCells (at most 2^32 - 1)");
    }
    if(read_size < 1 || buffer_size < read_size || buffer_size > 4294967295.0) {
        Rcpp::stop("need 0 < read_size <= buffer_size");
    }

    const std::string prefix = group.empty() ? "" : group + "/";
    const uint32_t rows = static_cast<uint32_t>(row_count);
    const uint32_t buffer = static_cast<uint32_t>(buffer_size), read = static_cast<uint32_t>(read_size);
    const ArrayNames names{index_array, value_array, ptr_array};
    if(type == "uint32_t") return build_loader<uint32_t>(z5, path, prefix, names, rows, row_names, col_names, buffer, read);
    if(type == "uint64_t") return build_loader<uint64_t>(z5, path, prefix, names, rows, row_names, col_names, buffer, read);
    if(type == "float")    return build_loader<float>(z5, path, prefix, names, rows, row_names, col_names, buffer, read);
    if(type == "double")   return build_loader<double>(z5, path, prefix, names, rows, row_names, col_names, buffer, read);
    Rcpp::stop("unsupported matrix type '%s'", type.c_str());
}
