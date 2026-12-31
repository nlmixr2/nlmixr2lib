#' Read a model from the nlmixr2 model database
#'
#' @param name The name of the model (must be one of \code{modeldb$name})
#' @return The model as a function
#' @export
#' @examples
#' readModelDb("PK_1cmt")
readModelDb <- function(name) {
  .fileName <- .modelDbFile(name)
  ret <- eval(parse(file = .fileName, keep.source = TRUE))
  msg <- attr(ret, "message")
  if (!is.null(msg)) {
    cli::cli_alert_info(msg, class = "nlmixr2lib_model_message")
  }
  ret
}

# The path of the file of the registered model `name`: the registry's filename
# when it exists as given, else that file within the package.
.modelDbFile <- function(name) {
  .modeldb <- .modelDbIndex(system.file("modeldb.rds", package = "nlmixr2lib"))
  if (!(name %in% .modeldb$name)) {
    stop("'name' not in database")
  }
  .fileName <- .modeldb$filename[.modeldb$name == name]
  if (!file.exists(.fileName)) {
    .fileName <- system.file(file.path("modeldb", .fileName), package = "nlmixr2lib")
  }
  .fileName
}

# The last registry index read, and the file state it was read from.
.modelDbIndexCache <- new.env(parent = emptyenv())

# The `name` and `filename` columns of the registry at `path`. Decompressing the
# registry takes about 0.4 s and a by-name convention check looks a model up
# twice, so the columns are kept for the session. The file's size and
# modification time are part of the key because buildModelDb() rewrites the
# registry within a session.
.modelDbIndex <- function(path) {
  key <- list(path = path, size = file.size(path), mtime = file.mtime(path))
  if (!identical(key, .modelDbIndexCache$key)) {
    registry <- readRDS(path)
    # Without this a registry that lost a column would report every model as
    # "not in database".
    absent <- setdiff(c("name", "filename"), names(registry))
    if (length(absent)) {
      stop("model registry '", path, "' has no column ", paste0("'", absent, "'", collapse = ", "), call. = FALSE)
    }
    .modelDbIndexCache$index <- as.list(registry)[c("name", "filename")]
    .modelDbIndexCache$key <- key
  }
  .modelDbIndexCache$index
}
