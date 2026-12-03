# mgcv eval()s a general family's expression-valued slots (initialize, postproc)
# in its own frames, where circlss's namespace is not on the search path: a
# circlss object named there resolves under devtools::load_all(), which attaches
# every internal, but not from the installed package. Such helpers are fetched
# by name with getFromNamespace(), so no free symbol in those slots may name a
# circlss object. Checked statically, since a fit under load_all() cannot fail.

## Names bound inside an expression: assignment targets, for-loop variables and
## the formals of any function defined in it.
.bound_names <- function(e) {
  out <- character()
  walk <- function(x) {
    if (is.call(x)) {
      if (is.symbol(x[[1]])) {
        h <- as.character(x[[1]])
        if (h %in% c("<-", "=", "<<-", "for") && is.symbol(x[[2]]))
          out <<- c(out, as.character(x[[2]]))
        if (h == "function") out <<- c(out, names(x[[2]]))
      }
      for (el in as.list(x)) if (!missing(el)) walk(el)
    } else if (is.expression(x)) {
      for (el in as.list(x)) walk(el)
    }
  }
  walk(e)
  unique(out)
}

test_that("the slots mgcv evaluates in its own frame name no circlss object", {
  ns <- asNamespace("circlss")
  ns_objs <- ls(ns, all.names = TRUE)
  fams <- grep("^[^.].*lss$", ns_objs, value = TRUE)
  expect_gte(length(fams), 14L)
  n_slots <- 0L
  for (nm in fams) {
    fam <- get(nm, envir = ns)()
    expect_s3_class(fam, "general.family")
    for (slot in names(fam)) {
      x <- fam[[slot]]
      if (!(is.expression(x) || is.language(x))) next
      n_slots <- n_slots + 1L
      free <- setdiff(all.names(x), .bound_names(x))
      expect_identical(intersect(free, ns_objs), character(),
                       label = paste0(nm, "()$", slot))
    }
  }
  expect_gte(n_slots, 2L * length(fams))   # initialize and postproc of each
})
