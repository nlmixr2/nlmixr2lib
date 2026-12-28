# Compile the YAML registers into package data. Run alongside the model
# registry when regenerating documentation:
#
#   Rscript -e 'devtools::load_all("."); source("data-raw/build-registers.R")'
#
# The YAML under data-raw/ is the authoring format and does not ship
# (data-raw is Rbuildignored); the compiled objects are what the package reads.

registerDirs <- function(root = "data-raw/registers") {
  list.dirs(root, recursive = FALSE)
}

buildAllRegisters <- function(packageDirectory = ".") {
  for (d in registerDirs(file.path(packageDirectory, "data-raw/registers"))) {
    r <- buildYamlDb(d, write = TRUE, packageDirectory = packageDirectory)
    message(sprintf(
      "%-22s %5d names, %3d patterns -> data/%s.rda",
      basename(d),
      length(r$entries),
      length(r$patterns),
      r$schema$data_object
    ))
  }
  invisible(NULL)
}

if (sys.nframe() == 0L) {
  buildAllRegisters()
}
