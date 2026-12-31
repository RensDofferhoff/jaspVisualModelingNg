#' Module descriptor for `jaspVisualModelingNg` (discovered by `jaspNg`).
#' @export
MODULE <- jaspNg::jasp_module(
  name     = "jaspVisualModelingNg",
  version  = "0.1.0",
  analyses = list(
    flexplot = flexplot,
    linmod   = linmod,
    mixedmod = mixedmod,
    glinmod  = glinmod
  )
)

.onLoad <- function(libname, pkgname) {
  options(mc.cores = 1L)
  jaspNg::jasp_bind_package_metadata(asNamespace(pkgname), pkgname)
}
