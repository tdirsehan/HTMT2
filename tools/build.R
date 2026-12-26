# Build a local .jmo for a matching desktop installation. No global installs.
stopifnot(file.exists("jamovi/0000.yaml"), requireNamespace("jmvtools", quietly = TRUE))
source("tests/core.R")
jmc <- system.file("node_modules", "jamovi-compiler", "index.js",
                   package = "jmvtools", mustWork = TRUE)
node <- node::node()
args <- c(shQuote(jmc), "--build", ".", "--skip-deps")
if (Sys.info()[["sysname"]] == "Darwin") {
    bundle <- Sys.getenv("JAMOVI_HOME", "/Applications/jamovi.app")
    version <- readLines(file.path(bundle, "Contents/Resources/jamovi/version"),
                         n = 1, warn = FALSE)
    args <- c(args, "--home", shQuote(bundle), "--assume-app-version", version)
} else if (nzchar(Sys.getenv("JAMOVI_HOME"))) {
    args <- c(args, "--home", shQuote(Sys.getenv("JAMOVI_HOME")))
}
stopifnot(system2(node, args) == 0)
