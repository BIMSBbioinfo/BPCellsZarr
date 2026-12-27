# Helpers for the zarr stores, shared by the matrix readers and writers.

# The path of `name` within the group `group`, where "" is the store itself
zarr_child <- function(group, name) {
  if (nzchar(group)) paste0(group, "/", name) else name
}

# The length of the array `key`, or NULL if there is none
zarr_array_length <- function(path, key) {
  info <- tryCatch(Rcppz5::z5_info(path, key), error = function(e) NULL)
  if (is.null(info)) NULL else info$shape
}

# Strip the slashes around a group path
zarr_clean_group <- function(group) gsub("^/+|/+$", "", group)

# Arguments the writers share. The value is the zarr format as an integer, or
# NULL for "that of the store".
check_write_options <- function(chunk_size, codec, level, zarr_format, buffer_size, overwrite) {
  check_positive_number(chunk_size, "chunk_size")
  check_positive_number(buffer_size, "buffer_size")
  if (!is.null(codec)) check_single_string(codec, "codec")
  if (!is.null(level)) check_positive_number(level, "level")
  if (is.null(zarr_format)) {
    zarr_format <- NULL
  } else if (!is.numeric(zarr_format) || length(zarr_format) != 1L || !zarr_format %in% 2:3) {
    stop("`zarr_format` must be 2 or 3", call. = FALSE)
  }
  if (!is.logical(overwrite) || length(overwrite) != 1L || is.na(overwrite)) {
    stop("`overwrite` must be TRUE or FALSE", call. = FALSE)
  }
  if (is.null(zarr_format)) NULL else as.integer(zarr_format)
}

# The zarr format a writer uses when it is not given one: that of the store the
# path is in or is the root of (a store holds one format), otherwise 2
zarr_default_format <- function(path) {
  repeat {
    if (file.exists(file.path(path, ".zgroup"))) return(2L)
    if (file.exists(file.path(path, "zarr.json"))) return(3L)
    parent <- dirname(path)
    if (identical(parent, path)) return(2L)
    path <- parent
  }
}

# Remove the consolidated metadata of the group `path` and of the groups above
# it: a copy of the metadata of everything below, made when an AnnData or
# SpatialData store was written, which does not list what was added since.
drop_consolidated_metadata <- function(path) {
  repeat {
    if (!file.exists(file.path(path, ".zgroup")) && !file.exists(file.path(path, "zarr.json"))) break
    tryCatch(
      Rcppz5::z5_drop_consolidated(path),
      error = function(e) {
        warning(
          "could not remove the consolidated metadata of '", path, "', which does not list the ",
          "new matrix: ", conditionMessage(e), call. = FALSE
        )
      }
    )
    parent <- dirname(path)
    if (identical(parent, path)) break
    path <- parent
  }
  invisible(NULL)
}

# The matrix a writer is given, as an IterableMatrix of a type BPCells can write
check_writable_matrix <- function(mat) {
  if (methods::is(mat, "dgCMatrix")) mat <- methods::as(mat, "IterableMatrix")
  if (!methods::is(mat, "IterableMatrix")) stop("`mat` must be an IterableMatrix or a dgCMatrix", call. = FALSE)
  type <- matrix_type(mat)
  if (!type %in% c("uint32_t", "float", "double")) {
    stop(
      "cannot write a matrix of type '", type, "': BPCells writes uint32_t, float and double ",
      "matrices (see BPCells::convert_matrix_type())",
      call. = FALSE
    )
  }
  mat
}

# Write one or more groups of a store so that a failure, or an interrupt, leaves
# nothing behind and keeps what was there.
#
# Each piece is `list(group, write, replace)`: `write(tmp_group)` fills a
# temporary group next to `group`, and `replace` says that there is a group to
# replace. The first piece is the one the caller asked for. The pieces are
# written first and moved into place afterwards, in order, with the old group
# kept until all of them are there; if that fails, the moves are undone. If
# `finish` is given it runs last, and a failure in it undoes the moves too. The
# store and the groups on the way are created when needed, and removed again
# if the write fails.
#
# `replaceable(path, group)` tells whether an existing group of the first piece
# may be replaced, and `what` describes such a group for the error message.
zarr_write_group <- function(path, pieces, zarr_format, overwrite, replaceable, what, finish = NULL) {
  main <- pieces[[1]]$group
  if (file.exists(file.path(path, main))) {
    if (!overwrite) {
      stop("'", main, "' already exists in '", path, "'. Use `overwrite = TRUE` to replace it.", call. = FALSE)
    }
    if (!replaceable(path, main)) {
      stop("'", main, "' in '", path, "' does not hold ", what, ", so it is not replaced", call. = FALSE)
    }
    pieces[[1]]$replace <- TRUE
  }

  # temporary groups next to the targets, which is also where the store and the
  # groups on the way get created
  parent <- dirname(main)
  parent <- if (identical(parent, ".")) "" else parent
  for (i in seq_along(pieces)) {
    pieces[[i]]$tmp <- paste0(pieces[[i]]$group, ".", basename(tempfile("writing-")))
  }
  tmp_dirs <- vapply(pieces, function(p) file.path(path, p$tmp), "")
  # the highest directory that does not exist yet: all of it is ours to remove
  # if writing fails
  levels <- c(path, if (nzchar(parent)) file.path(path, Reduce(file.path, strsplit(parent, "/")[[1]], accumulate = TRUE)))
  created <- levels[!dir.exists(levels)][1]
  done <- FALSE
  on.exit({
    unlink(tmp_dirs, recursive = TRUE, force = TRUE)
    if (!done && !is.na(created)) unlink(created, recursive = TRUE, force = TRUE)
  }, add = TRUE)
  Rcppz5::z5_create_group(path, parent, zarr_format = zarr_format)

  for (p in pieces) p$write(p$tmp)

  # move them into place, keeping the old groups until the new ones are there
  undo <- list()
  backups <- character(0)
  rollback <- function() for (u in rev(undo)) u()
  # the main group is moved last, so that the others are there when it is
  for (p in rev(pieces)) {
    target <- file.path(path, p$group)
    backup <- NULL
    if (isTRUE(p$replace)) {
      backup <- paste0(target, ".", basename(tempfile("old-")))
      if (!file.rename(target, backup)) {
        rollback()
        stop("could not move the existing '", p$group, "' out of the way", call. = FALSE)
      }
    }
    if (!file.rename(file.path(path, p$tmp), target)) {
      if (!is.null(backup)) file.rename(backup, target)
      rollback()
      stop("could not move the new '", p$group, "' into place", call. = FALSE)
    }
    undo[[length(undo) + 1L]] <- local({
      target <- target
      backup <- backup
      function() {
        unlink(target, recursive = TRUE, force = TRUE)
        if (!is.null(backup)) file.rename(backup, target)
      }
    })
    backups <- c(backups, backup)
  }
  if (!is.null(finish)) {
    tryCatch(finish(), error = function(e) {
      rollback()
      stop(conditionMessage(e), call. = FALSE)
    })
  }
  done <- TRUE
  unlink(backups, recursive = TRUE, force = TRUE)
  invisible(NULL)
}
