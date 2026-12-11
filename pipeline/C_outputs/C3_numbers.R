# Collects reported numbers into output/numbers.json.

source("pipeline/R/00_config.R"); source("pipeline/R/00_functions.R")
fr <- list.files(OUT_NUM, pattern = "\\.json$", full.names = TRUE)
all <- list()
for (f in fr) {
  x <- fromJSON(f, simplifyVector = FALSE)
  dup <- intersect(names(x), names(all))
  if (length(dup)) stop("duplicate number keys across scripts: ", paste(dup, collapse = ", "))
  for (k in names(x)) x[[k]]$source <- basename(f)
  all <- c(all, x)
}
all <- all[order(names(all))]
write_json(all, file.path(OUT, "numbers.json"), auto_unbox = TRUE, pretty = TRUE, digits = NA)
flat <- rbindlist(lapply(names(all), function(k) data.table(name = k, display = all[[k]]$display,
                                                          value = as.character(all[[k]]$value), source = all[[k]]$source)))
fwrite(flat, file.path(OUT, "numbers.csv"))
msg("numbers.json:", length(all), "numbers from", length(fr), "scripts", if (TEST_MODE) "[TEST MODE: reduced bootstrap sizes]" else "")
