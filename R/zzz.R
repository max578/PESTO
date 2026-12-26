# The three hooks S7 documents in ?S7::S7_on_load. S7_on_build() stays at the
# top level of the last file: it removes the copy of `print` that defining an
# S7 method for it leaves in the namespace, which hides every S3 print method.
.onLoad <- function(libname, pkgname) {
  S7::S7_on_load()
}

.onUnload <- function(libpath) {
  S7::S7_on_unload()
}

.onAttach <- function(libname, pkgname) {
  packageStartupMessage(
    pkgname, " ", utils::packageVersion(pkgname), "\n",
    "  Development release: all exports are experimental, and it is not on CRAN."
  )
}

S7::S7_on_build()
