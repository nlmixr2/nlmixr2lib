# Navigate to a named block (ini or model) within an nlmixr2 model function.
#
# Returns the block's {…} expression, so:
#   findBlock(f, "ini")[[2]]   is the first statement inside ini()
#   findBlock(f, "model")[[3]] is the second statement inside model()
#
# Why this helper instead of raw positional indexing?
#
# functionBody(f)[[n]] encodes the absolute position of the block within the
# function, so every metadata field added before ini()/model() (description,
# reference, units, dosing, …) shifts n and breaks the assertion.  By searching
# for the call by name we decouple the test from everything that sits above the
# block.  The inner indices (e.g. [[10]] for the 10th statement inside the
# block) are still positional, but they only change when the block's own
# content changes — which is exactly what the test is verifying.
findBlock <- function(f, block_name) {
  b <- functionBody(f)
  for (i in seq_along(b)) {
    node <- b[[i]]
    if (is.call(node) && identical(node[[1]], as.name(block_name))) {
      return(node[[2]])
    }
  }
  stop("`", block_name, "` block not found in function body")
}

# The parsed model({}) body of every installed modeldb file, named by file
# basename. Read from the source text rather than by instantiating the models,
# which takes seconds instead of the quarter hour ~2500 rxode2 builds cost.
# Files without a model({}) block, or whose block does not parse on its own,
# are left out.
.modelDbModelBodies <- function(root = system.file("modeldb", package = "nlmixr2lib")) {
  files <- list.files(root, pattern = "[.]R$", recursive = TRUE, full.names = TRUE)
  out <- list()
  for (f in files) {
    txt <- paste(readLines(f, warn = FALSE), collapse = "\n")
    m <- regexpr("model\\s*\\(\\s*\\{", txt)
    if (m < 0) {
      next
    }
    open <- m + attr(m, "match.length") - 1L
    chars <- strsplit(substring(txt, open), "")[[1]]
    depth <- 0L
    close <- NA_integer_
    for (i in seq_along(chars)) {
      if (chars[[i]] == "{") {
        depth <- depth + 1L
      }
      if (chars[[i]] == "}") {
        depth <- depth - 1L
        if (depth == 0L) {
          close <- i
          break
        }
      }
    }
    if (is.na(close)) {
      next
    }
    body <- substring(txt, open, open + close - 1L)
    e <- tryCatch(str2lang(body), error = function(e) NULL)
    if (is.null(e)) {
      next
    }
    out[[basename(f)]] <- e
  }
  out
}
