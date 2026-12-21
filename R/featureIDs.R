# Optional metabolite IDs (e.g. HMDB) supplied with the input data.
#
# Input rule: the IDs sit in their own row (samplesAreRows = TRUE) or column (samplesAreRows = FALSE),
# in position 1 or 2 (before or after the metabolite names). Its first cell must start with "HMDB"
# (any case, e.g. "HMDB", "HMDB ID"). Cells are carried over as written (HMDB, METPA, blank, ...).
# Either every sheet of the input file has the ID row/column, or none does.
#
# findIdPosition() locates the ID row/column of one sheet; addFeatureIDs() adds an HMDBID column
# to the output tables once the run is complete.

# Is a cell's text an ID or name? (has a letter; below-detection notes like "<LOD" or "ND" don't count)
isIdText <- function(x) {
  x <- trimws(x)
  grepl("[A-Za-z]", x) & !grepl("^[<>]", x) & !toupper(x) %in% c("NA", "N/A", "ND", "NAN", "INF", "-INF")
}

# Fraction of the non-blank cells that are text; NA when every cell is blank
fracText <- function(x) {
  x <- x[!is.na(x) & trimws(x) != ""]
  if (length(x) == 0) return(NA)
  mean(isIdText(x))
}

# Returns 0 (no ID row/column), 1 or 2 for one sheet
findIdPosition <- function(inputFile, sheet, samplesAreRows) {
  top <- suppressMessages(readxl::read_excel(inputFile, sheet = sheet, col_names = FALSE, col_types = "text",
                                             n_max = if (samplesAreRows) 2 else Inf))
  if (nrow(top) < 2 || ncol(top) < 2) return(0)
  where <- if (samplesAreRows) "row" else "column"
  if (samplesAreRows) {
    labels <- c(top[[1]][1], top[[1]][2])            # cells A1 and A2
    cells <- function(k) unlist(top[k, -1])          # rest of row k
  } else {
    labels <- c(top[[1]][1], top[[2]][1])            # cells A1 and B1
    cells <- function(k) top[[k]][-1]                # rest of column k
  }
  pos <- which(!is.na(labels) & grepl("^\\s*HMDB", labels, ignore.case = TRUE))

  if (length(pos) == 2) {
    stop("Sheet '", sheet, "': both ", where, " 1 and ", where, " 2 are labelled HMDB; only the ID ", where, " should be.")
  }
  if (length(pos) == 1) {
    f <- fracText(cells(pos))
    if (!is.na(f) && f < 0.5) {
      stop("Sheet '", sheet, "': ", where, " ", pos, " is labelled '", labels[pos], "' but holds numbers, not IDs.")
    }
    return(pos)
  }
  # no label: in a normal file, row/column 2 is the first sample's values (numbers)
  f <- fracText(cells(2))
  if (!is.na(f) && f >= 0.5) {
    stop("Sheet '", sheet, "': ", where, " 2 holds text instead of sample values, so ", where,
         " 1 or 2 looks like an unlabelled ID ", where, ". If it holds HMDB IDs, label its first cell HMDB (e.g. 'HMDB ID').")
  }
  0
}

# Adds an HMDBID column (after the metabolite name) to every output table that lists metabolites.
# Runs at the very end of runModac(), so no step that reads these files sees the extra column.
addFeatureIDs <- function(outdir, ids, colName = "HMDBID") {
  lookup <- function(x) unname(ids[as.character(x)])
  insertAfter <- function(df, col, values) {
    k <- match(col, names(df))
    new <- data.frame(values, check.names = FALSE)
    names(new) <- colName
    cbind(df[, seq_len(k), drop = FALSE], new, df[, -seq_len(k), drop = FALSE])
  }
  files <- function(dir, pattern) list.files(file.path(outdir, dir), pattern = pattern, full.names = TRUE)

  # Report, FullReport and volcano tables: metabolites in the ID column
  for (f in c(files("report", "^(Full)?Report_.*\\.xlsx$"), files("volcano_plots", "^VolcanoPlot_.*\\.xlsx$"))) {
    df <- openxlsx::read.xlsx(f, check.names = FALSE, sep.names = " ")
    openxlsx::write.xlsx(insertAfter(df, "ID", lookup(df$ID)), f, rowNames = FALSE, overwrite = TRUE)
  }

  # Heatmap tables (no header): column 1 = "", "Metabolite", then the metabolites
  for (f in files("heatmaps", "^heatmap_.*\\.xlsx$")) {
    df <- openxlsx::read.xlsx(f, colNames = FALSE, skipEmptyRows = FALSE, skipEmptyCols = FALSE)
    newcol <- c(NA, colName, lookup(df[-(1:2), 1]))
    df <- cbind(df[, 1, drop = FALSE], newcol, df[, -1, drop = FALSE])
    openxlsx::write.xlsx(df, f, rowNames = FALSE, colNames = FALSE, overwrite = TRUE)
  }

  # Dropped features: one sheet per comparison, metabolites in the feature column
  f <- file.path(outdir, "report", "DroppedFeatures.xlsx")
  if (file.exists(f)) {
    sheets <- openxlsx::getSheetNames(f)
    dfs <- lapply(sheets, function(s) {
      df <- openxlsx::read.xlsx(f, sheet = s, check.names = FALSE, sep.names = " ")
      insertAfter(df, "feature", lookup(df$feature))
    })
    names(dfs) <- sheets
    openxlsx::write.xlsx(dfs, f, rowNames = FALSE, overwrite = TRUE)
  }

  # raw and normalized data: samples are rows and metabolites the header, so the IDs go in
  # row 2 under each metabolite (first cell "HMDBID", the same layout runModac reads as input)
  for (f in file.path(outdir, "report", c("raw_data.xlsx", "normalized_data.xlsx"))) {
    if (!file.exists(f)) next
    df <- openxlsx::read.xlsx(f, check.names = FALSE, sep.names = " ")
    wb <- openxlsx::createWorkbook()
    openxlsx::addWorksheet(wb, "Sheet 1")
    openxlsx::writeData(wb, 1, t(names(df)), startRow = 1, colNames = FALSE)
    openxlsx::writeData(wb, 1, t(c(colName, lookup(names(df)[-1]))), startRow = 2, colNames = FALSE)
    openxlsx::writeData(wb, 1, df, startRow = 3, colNames = FALSE)
    openxlsx::saveWorkbook(wb, f, overwrite = TRUE)
  }

  print(cat("##### Added", colName, "column to the report tables (", sum(!is.na(ids)), "metabolites with an ID ) #####\n"))
}
