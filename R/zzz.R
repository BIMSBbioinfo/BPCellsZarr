.onLoad <- function(libname, pkgname) {
  # The C++ code was compiled against the headers BPCells installs for other
  # packages (src/bpcells_check.h stops the build without them). A BPCells that
  # has been reinstalled since, from a source that does not install them, can
  # cause crashes rather than errors, because the classes are shared by layout.
  header <- system.file("include", "BPCells", "R_xptr_wrapper.h", package = "BPCells")
  if (!nzchar(header)) {
    warning(
      "BPCellsZarr was built against the C++ headers of BPCells, but the BPCells ",
      "that is installed (", dirname(system.file(package = "BPCells")), ") does not provide them. ",
      "Reinstall BPCells from the companion_tools branch of BIMSBbioinfo/BPCells, then BPCellsZarr:\n",
      "  remotes::install_github(\"BIMSBbioinfo/BPCells/r\", ref = \"companion_tools\")",
      call. = FALSE
    )
  }
  invisible()
}
