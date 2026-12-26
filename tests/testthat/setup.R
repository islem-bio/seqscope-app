suppressPackageStartupMessages(library(Biostrings))

# testthat exécute les tests depuis tests/testthat : remonter de deux niveaux.
for (f in list.files("../../R", pattern = "^(fct|utils|mod)_.*[.]R$", full.names = TRUE)) {
  source(f)
}

data_path <- function(...) file.path("..", "..", "data", ...)
