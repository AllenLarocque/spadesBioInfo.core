# Fixture: a finished run folder for cross-run tests.
# `tables` is list(<module> = list(<table> = data.frame)). Returns the folder.
# Tables are written after `runStart`, parameters.csv after the tables, runInfo.csv last.
makeCrossRun <- function(dir, amplicon, tables, modules = names(tables),
                         runStart = Sys.time() - 3600) {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  for (m in names(tables)) {
    td <- file.path(dir, m, "tables")
    dir.create(td, recursive = TRUE, showWarnings = FALSE)
    for (t in names(tables[[m]])) {
      f <- file.path(td, paste0(t, ".rds"))
      saveRDS(tables[[m]][[t]], f)
      Sys.setFileTime(f, runStart + 600)
    }
  }
  pf <- file.path(dir, "parameters.csv")
  utils::write.csv(data.frame(module = character(), param = character(), default = character(),
                              value = character(), changed = logical(), resolved = character()),
                   pf, row.names = FALSE)
  Sys.setFileTime(pf, runStart + 1200)
  writeRunInfo(dir, "runInfo.csv", paste0("run-", amplicon), runStart, Sys.time(),
               amplicon, "full", modules)
  dir
}
