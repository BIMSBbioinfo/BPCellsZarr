// Zarr arrays, read through Rcppz5, as the sources BPCells builds a matrix
// from. Only the plain-C headers of the two packages are included: no z5, no
// codec libraries, and C++17 is enough.

#include <algorithm>
#include <cstring>
#include <memory>
#include <string>

#include <Rcpp.h>
#include <BPCells/c_api.h>
#include <Rcppz5/c_api.h>

namespace {

    // One zarr array being streamed: BPCells' size() / seek() / load() on top
    // of Rcppz5's open-once, read-a-region interface.
    struct ZarrSource {
        const Rcppz5_api * api;
        Rcppz5_array * array;
        Rcppz5_type read_as;   // the type BPCells wants; Rcppz5 converts, range-checked
        uint64_t size;
        uint64_t pos;
    };

    uint64_t source_size(void * ctx) {
        return static_cast<ZarrSource *>(ctx)->size;
    }

    void source_seek(void * ctx, uint64_t pos) {
        static_cast<ZarrSource *>(ctx)->pos = pos;
    }

    int source_load(void * ctx, void * out, uint64_t count, uint64_t * loaded,
                    char * err, size_t err_len) {
        ZarrSource * s = static_cast<ZarrSource *>(ctx);
        const uint64_t n = s->pos < s->size ? std::min(count, s->size - s->pos) : 0;
        if(n > 0) {
            uint64_t offset = s->pos, region = n;
            if(s->api->read(s->array, &offset, &region, s->read_as, out, err, err_len) != 0) {
                return 1;
            }
        }
        s->pos += n;
        *loaded = n;
        return 0;
    }

    void source_release(void * ctx) {
        ZarrSource * s = static_cast<ZarrSource *>(ctx);
        if(s != nullptr) {
            s->api->close(s->array);
            delete s;
        }
    }

    // Owns a source until it is handed to BPCells, so that an error while
    // opening the next one cannot leak it.
    class SourceHolder {
        public:
            SourceHolder() {std::memset(&src_, 0, sizeof src_);}
            ~SourceHolder() {
                if(src_.ctx != nullptr && src_.release != nullptr) {
                    src_.release(src_.ctx);
                }
            }
            SourceHolder(const SourceHolder &) = delete;
            SourceHolder & operator=(const SourceHolder &) = delete;

            void reset(const BPCells_num_source & src) {src_ = src;}
            uint64_t size() const {return src_.size(src_.ctx);}
            BPCells_num_source give() {
                BPCells_num_source out = src_;
                std::memset(&src_, 0, sizeof src_);
                return out;
            }

        private:
            BPCells_num_source src_;
    };

    Rcppz5_type rcppz5_type(const BPCells_type type) {
        switch(type) {
            case BPCELLS_UINT32: return RCPPZ5_UINT32;
            case BPCELLS_UINT64: return RCPPZ5_UINT64;
            case BPCELLS_FLOAT:  return RCPPZ5_FLOAT32;
            case BPCELLS_DOUBLE: return RCPPZ5_FLOAT64;
            default: break;
        }
        Rcpp::stop("unsupported BPCells matrix type");
        return RCPPZ5_TYPE_UNSUPPORTED;
    }

    BPCells_type bpcells_type(const std::string & name) {
        if(name == "uint32_t") return BPCELLS_UINT32;
        if(name == "uint64_t") return BPCELLS_UINT64;
        if(name == "float")    return BPCELLS_FLOAT;
        if(name == "double")   return BPCELLS_DOUBLE;
        Rcpp::stop("unsupported matrix type '%s'", name.c_str());
        return BPCELLS_TYPE_UNSUPPORTED;
    }

    void open_source(SourceHolder & holder, const Rcppz5_api * api, const std::string & path,
                     const std::string & key, const BPCells_type type) {
        char err[512];
        Rcppz5_array * array = api->open(path.c_str(), key.c_str(), err, sizeof err);
        if(array == nullptr) {
            Rcpp::stop("%s", err);
        }
        std::unique_ptr<ZarrSource> source(new ZarrSource{api, array, rcppz5_type(type), 0, 0});
        // the source owns the array from here on
        BPCells_num_source src;
        src.type = type;
        src.ctx = source.get();
        src.size = source_size;
        src.seek = source_seek;
        src.load = source_load;
        src.release = source_release;
        holder.reset(src);
        source.release();

        ZarrSource * s = static_cast<ZarrSource *>(src.ctx);
        if(api->ndim(array) != 1) {
            Rcpp::stop("'%s' must be a 1D array, it has %d dimensions", key.c_str(), static_cast<int>(api->ndim(array)));
        }
        if(api->dtype(array) == RCPPZ5_TYPE_UNSUPPORTED) {
            Rcpp::stop("'%s' does not hold numbers", key.c_str());
        }
        api->shape(array, &s->size, 1);
    }

}

// A BPCells matrix loader over the arrays `indices`, `data` and `indptr` of
// the CSC sparse matrix stored in group `group` of the zarr store `path`.
// `type` is one of "uint32_t", "uint64_t", "float", "double"; `row_names` and
// `col_names` have the orientation of the CSC matrix (character(0) for none).
// [[Rcpp::export]]
SEXP zarr_csc_loader_cpp(std::string path, std::string group, std::string type,
                         double row_count, Rcpp::CharacterVector row_names,
                         Rcpp::CharacterVector col_names, double buffer_size, double read_size) {
    const Rcppz5_api * z5 = Rcppz5_load_api();
    if(z5 == nullptr) {
        Rcpp::stop("the installed Rcppz5 is older than this BPCellsZarr needs");
    }
    const BPCells_api * bp = BPCells_load_api();
    if(bp == nullptr) {
        Rcpp::stop("the installed BPCells is older than this BPCellsZarr needs");
    }
    if(row_count < 0 || row_count > 4294967295.0) {
        Rcpp::stop("the matrix has too many rows for BPCells (at most 2^32 - 1)");
    }

    const std::string prefix = group.empty() ? "" : group + "/";
    SourceHolder index, value, col_ptr;
    open_source(index, z5, path, prefix + "indices", BPCELLS_UINT32);
    open_source(value, z5, path, prefix + "data", bpcells_type(type));
    open_source(col_ptr, z5, path, prefix + "indptr", BPCELLS_UINT64);
    if(index.size() != value.size()) {
        Rcpp::stop("'%sindices' and '%sdata' have different lengths (%.0f and %.0f)", prefix.c_str(),
                   prefix.c_str(), static_cast<double>(index.size()), static_cast<double>(value.size()));
    }
    if(col_ptr.size() == 0) {
        Rcpp::stop("'%sindptr' is empty", prefix.c_str());
    }

    BPCells_csc_matrix matrix;
    matrix.index = index.give();
    matrix.value = value.give();
    matrix.col_ptr = col_ptr.give();
    matrix.row_count = static_cast<uint32_t>(row_count);

    SEXP loader = R_NilValue;
    char err[512];
    if(bp->make_csc_matrix(&matrix, row_names, col_names, static_cast<uint32_t>(buffer_size),
                           static_cast<uint32_t>(read_size), &loader, err, sizeof err) != 0) {
        Rcpp::stop("%s", err);
    }
    return loader;
}
