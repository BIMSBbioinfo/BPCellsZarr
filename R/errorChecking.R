# Argument checks for the exported functions.

check_single_string <- function(x, name) {
  if (!is.character(x) || length(x) != 1L || is.na(x)) {
    stop("`", name, "` must be a single string", call. = FALSE)
  }
}

check_positive_number <- function(x, name) {
  if (!is.numeric(x) || length(x) != 1L || is.na(x) || x < 1) {
    stop("`", name, "` must be a positive number", call. = FALSE)
  }
}
