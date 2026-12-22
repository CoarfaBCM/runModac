# =============================================================================
# splitLipidomics.R
#
# Reusable functions for splitting a targeted-lipidomics export into per-class
# workbooks, grouped by internal standard (ISTD).
#
# This file contains function definitions ONLY - sourcing it has no side effects.
#
#   detectIstdGroups(row1, row2)                  -> data.frame of ISTD groups
#   splitLipidomics(inputFile, outDir, ...)       -> writes workbooks, returns groups
#   writeNormSettings(groups, outDir, ...)        -> writes runModac settings files
#   prepLipidomics(inputFile, splitDir, ...)      -> both writers in one call
#
# The writer functions take a 'methods' argument - "istd", "iqr", or both (the
# default) - so a project can prepare the input workbook and settings file for
# either normalization strategy on its own:
#
#   prepLipidomics(f, splitDir, settingsDir)                      # both
#   prepLipidomics(f, splitDir, settingsDir, methods = "iqr")     # IQR only
#   prepLipidomics(f, splitDir, settingsDir, methods = "istd")    # ISTD only
#
# Input layout assumed (both metadata rows required):
#   row 1  = ISTD roster: for every lipid column, the name of the ISTD used for
#            that lipid's class. The ISTD's own column is typically blank here.
#   row 2  = column names (lipid compounds; the ISTD columns carry the ISTD name)
#   row 3+ = data, one row per sample/injection
#   col 1  = sample name
#
# Optional class row (classRow = TRUE): the core can add one more row ABOVE the
# layout above, giving each lipid's class (e.g. PC, TAG, CER). Everything else
# then moves down one row. The class row is copied to the top of every split
# sheet, so runModac(type = "targeted-lipidomics") can run its class-wise
# analysis. One ISTD may cover several classes; the class row is independent of
# the ISTDs.
#
# With the class row, the IQR workbook is split one sheet per CLASS (IQR is then
# computed within each class); without it, one sheet per ISTD group as before.
# Classes with fewer than 3 lipids get a warning: IQR on 1-2 values is degenerate
# (2 lipids always become +/-1).
#
# Exports without ISTDs (IQR-only requests): class row + lipid names + data, with
# no ISTD roster row and no ISTD columns. Needs classRow = TRUE and methods = "iqr".
#
# ISTD detection is derived entirely from the data - no hardcoded column
# positions and no dependence on cell highlighting:
#   1. The roster (unique non-NA values of row 1, after column 1) is the
#      definitive list of ISTDs used in the file.
#   2. Each roster entry is located in row 2 to find that ISTD's own column.
#   3. Sorted ISTD column positions become the group boundaries: an ISTD owns
#      every column after it up to (but not including) the next ISTD.
# =============================================================================


# ---- helpers ----------------------------------------------------------------

# Reduce a name to a comparison key: drop the ISTD marker (in any form and at
# any position), drop all whitespace, lowercase. Everything that identifies the
# compound - parentheses, ':', '_', '-', '+', '.', '/', '|' - is preserved.
istdKey <- function(x) {
  x <- gsub("\\(*ISTD\\)*", "", x, ignore.case = TRUE)
  x <- gsub("[[:space:]]+", "", x)
  tolower(x)
}

# Make a string safe for use as an Excel sheet name / R column name.
cleanName <- function(x, maxLen = 31) {
  x <- gsub("[^A-Za-z0-9_]", "_", x)
  x <- gsub("_+", "_", x)
  x <- gsub("^_|_$", "", x)
  substr(x, 1, maxLen)
}

# Validate the 'methods' argument shared by the writer functions.
# Accepts "istd", "iqr", or both (case-insensitive); errors on anything else.
checkMethods <- function(methods) {
  methods <- unique(tolower(as.character(methods)))
  if (!length(methods)) stop("At least one method must be requested ('istd' and/or 'iqr').")
  bad <- setdiff(methods, c("istd", "iqr"))
  if (length(bad)) {
    stop("Unknown method(s): ", paste(bad, collapse = ", "),
         ". Choose 'istd', 'iqr', or both.")
  }
  methods
}


# ---- ISTD group detection ---------------------------------------------------

# Identify the ISTD groups from the two metadata rows.
#
# row1, row2 : character vectors of equal length (the first two rows of the file)
# returns    : data.frame with one row per ISTD group -
#              istd_col   column index of the ISTD itself
#              istd_name  the ISTD name as written in row 2
#              first,last column range of the lipids belonging to that ISTD
#              n_lipids   number of lipid columns in the group
#
# Errors if a roster entry cannot be matched to exactly one column, or if two
# columns are indistinguishable after normalization. Warns if a match required
# normalization (i.e. row 1 and row 2 spell the ISTD differently) or if a group
# ends up with no lipids.
detectIstdGroups <- function(row1, row2) {

  stopifnot(length(row1) == length(row2))
  n <- length(row1)
  if (n < 3) stop("Need at least 3 columns (sample name + one ISTD + one lipid).")

  keys2 <- istdKey(row2)

  # Guardrail: normalization must not make two different columns identical,
  # otherwise a roster entry could silently resolve to the wrong column.
  nonEmpty <- keys2[!is.na(keys2) & nzchar(keys2)]
  if (anyDuplicated(nonEmpty)) {
    dupKeys <- unique(nonEmpty[duplicated(nonEmpty)])
    stop("Column names are ambiguous after normalization: ",
         paste(dupKeys, collapse = ", "),
         ". Resolve the duplicate names before splitting.")
  }

  # Step 1: the roster - unique non-NA row 1 values after the sample column.
  roster <- unique(row1[2:n])
  roster <- roster[!is.na(roster)]
  if (!length(roster)) {
    stop("No ISTD names found in row 1. Check that row 1 holds the ISTD roster.")
  }

  # Step 2: locate each roster entry in row 2. Exact match is preferred; the
  # normalized fallback covers files where the ISTD marker is written
  # inconsistently between the two rows.
  istdCol <- integer(length(roster))
  for (i in seq_along(roster)) {
    lab <- roster[i]
    hit <- which(row2 == lab)

    if (length(hit) == 0) {
      hit <- which(keys2 == istdKey(lab))
      if (length(hit) == 1) {
        warning("ISTD matched by normalization (row 1 and row 2 differ):\n",
                "  row 1: ", lab, "\n",
                "  row 2: ", row2[hit], call. = FALSE)
      }
    }

    if (length(hit) != 1) {
      stop("ISTD '", lab, "' matched ", length(hit),
           " columns in row 2 (expected exactly 1).",
           if (length(hit) > 1) paste0(" Columns: ", paste(hit, collapse = ", ")) else "")
    }
    istdCol[i] <- hit
  }

  # Step 3: sorted ISTD positions define the group boundaries.
  istdCol <- sort(istdCol)
  groups <- data.frame(
    istd_col  = istdCol,
    istd_name = row2[istdCol],
    first     = istdCol + 1L,
    last      = c(istdCol[-1] - 1L, n),
    stringsAsFactors = FALSE
  )
  groups$n_lipids <- groups$last - groups$first + 1L

  # Validation: every lipid in a group must point back to that group's ISTD.
  for (i in seq_len(nrow(groups))) {
    if (groups$n_lipids[i] < 1) {
      warning("ISTD '", groups$istd_name[i],
              "' (column ", groups$istd_col[i], ") has no lipid columns.",
              call. = FALSE)
      next
    }
    span <- row1[groups$first[i]:groups$last[i]]
    labs <- unique(span[!is.na(span)])
    if (length(labs) != 1) {
      stop("Columns ", groups$first[i], "-", groups$last[i],
           " reference ", length(labs), " different ISTDs in row 1: ",
           paste(labs, collapse = " | "),
           ". Group boundaries are inconsistent.")
    }
    if (istdKey(labs) != istdKey(groups$istd_name[i])) {
      stop("Columns ", groups$first[i], "-", groups$last[i],
           " reference ISTD '", labs, "' but the group's ISTD column is '",
           groups$istd_name[i], "'.")
    }
  }

  groups
}


# ---- splitting --------------------------------------------------------------

# Split a lipidomics export into one sheet per ISTD group.
#
# inputFile      : path to the source .xlsx
# outDir         : directory for the output workbook(s) (created if absent)
# methods        : which workbook(s) to write -
#                    "istd" keeps each group's ISTD column (written last)
#                    "iqr"  drops the ISTD column; with classRow = TRUE it is
#                           split one sheet per class instead of per ISTD
#                  default c("istd", "iqr") writes both
# istdFile,
# iqrFile        : output filenames for the two workbooks
# sheet          : sheet index or name to read from inputFile
# classRow       : TRUE if the export has the lipid class row on top (see
#                  header); it is then written as row 1 of every split sheet
#
# Sample names are copied verbatim from column 1 - this function does not
# rewrite them. runModac carries sample names as row names and reads with
# check.names = FALSE, so whatever is in column 1 reaches the analysis as
# written, hyphens, spaces and punctuation included. Two consequences:
#   - the comparison sheet of the settings file must spell the samples exactly
#     as column 1 does; that match is an exact string comparison and a mismatch
#     drops those samples silently;
#   - if you want shorter or tidier labels (e.g. dropping an acquisition-date
#     prefix that is identical on every sample), edit them in the source file.
#     Doing it there keeps one source of truth and leaves the change visible.
#
# returns (invisibly) the group table from detectIstdGroups(), with an added
# 'sheet_name' column giving the sheet each group was written to. The table is
# returned regardless of which workbooks were requested, so writeNormSettings()
# can always consume it.
splitLipidomics <- function(inputFile,
                            outDir,
                            methods = c("istd", "iqr"),
                            istdFile = "output_classes_split-ISTD.xlsx",
                            iqrFile = "output_classes_split-IQR.xlsx",
                            sheet = 1,
                            classRow = FALSE) {

  methods   <- checkMethods(methods)
  writeIstd <- "istd" %in% methods
  writeIqr  <- "iqr"  %in% methods

  if (!requireNamespace("openxlsx", quietly = TRUE)) {
    stop("Package 'openxlsx' is required.")
  }
  if (!file.exists(inputFile)) stop("Input file not found: ", inputFile)
  if (!dir.exists(outDir)) dir.create(outDir, recursive = TRUE)

  raw <- openxlsx::read.xlsx(inputFile, sheet = sheet, colNames = FALSE)
  off <- if (classRow) 1L else 0L   # rows taken by the optional class row
  if (nrow(raw) < 2 + off) stop("Expected at least ", 2 + off, " rows.")

  # With ISTDs: roster row + name row. Without ISTDs (IQR-only export): name row only.
  hasIstd <- any(grepl("ISTD", c(unlist(raw[1 + off, ]), unlist(raw[2 + off, ])), ignore.case = TRUE))
  nMeta <- if (hasIstd) 2L else 1L
  if (!hasIstd && !classRow) {
    stop("No ISTDs found in rows 1-2. An export without ISTDs needs the lipid class row ",
         "(classRow = TRUE), so the IQR workbook can be split by class.")
  }
  if (!hasIstd && writeIstd) {
    stop("No ISTDs found in the export, so the ISTD workbook can't be made. Use methods = \"iqr\".")
  }
  if (nrow(raw) < nMeta + off + 1) {
    stop("Expected at least ", nMeta + off + 1, " rows (", nMeta + off, " metadata rows + data).")
  }

  classes <- if (classRow) as.character(unlist(raw[1, ])) else NULL
  row1 <- if (hasIstd) as.character(unlist(raw[1 + off, ])) else NULL
  row2 <- as.character(unlist(raw[nMeta + off, ]))   # column names
  dat  <- raw[(nMeta + off + 1):nrow(raw), , drop = FALSE]

  # Catch a wrong classRow setting here, before it surfaces as a confusing ISTD error.
  if (!classRow && !any(grepl("ISTD", row1, ignore.case = TRUE)) &&
      any(grepl("ISTD", row2, ignore.case = TRUE))) {
    stop("Row 2 lists the ISTDs but row 1 does not: the export seems to have a lipid ",
         "class row on top. Use classRow = TRUE.")
  }
  if (classRow && any(grepl("ISTD", classes, ignore.case = TRUE))) {
    stop("Row 1 mentions ISTDs, so it looks like the ISTD roster rather than a class row. ",
         "Use classRow = FALSE if the export has no class row.")
  }

  # read.xlsx() returns every column as character because the two metadata rows
  # are text; restore the measurement columns to numeric so the output workbooks
  # hold real numbers rather than text-formatted ones.
  coerced <- 0
  for (j in 2:ncol(dat)) {
    before <- is.na(dat[[j]])
    dat[[j]] <- suppressWarnings(as.numeric(dat[[j]]))
    coerced <- coerced + sum(is.na(dat[[j]]) & !before)
  }
  if (coerced > 0) {
    warning(coerced, " cell(s) could not be read as numeric and became NA.",
            call. = FALSE)
  }

  if (hasIstd) {
    groups <- detectIstdGroups(row1, row2)
    message(sprintf("Detected %d ISTD groups covering %d lipid columns (%d samples).",
                    nrow(groups), sum(groups$n_lipids), nrow(dat)))
    allLipidCols <- unlist(lapply(seq_len(nrow(groups)), function(i) {
      if (groups$n_lipids[i] >= 1) groups$first[i]:groups$last[i]
    }))
  } else {
    allLipidCols <- 2:ncol(dat)
    if (anyDuplicated(row2[allLipidCols])) {
      stop("Duplicate lipid names in the name row: ",
           paste(unique(row2[allLipidCols][duplicated(row2[allLipidCols])]), collapse = ", "))
    }
    message(sprintf("No ISTDs: %d lipid columns (%d samples).", length(allLipidCols), nrow(dat)))
  }

  # Every lipid column needs a class; the ISTD columns may be blank.
  if (classRow) {
    lipidCols <- allLipidCols
    noClass <- lipidCols[is.na(classes[lipidCols]) | !nzchar(trimws(classes[lipidCols]))]
    if (length(noClass)) {
      stop("Blank lipid class in the class row (row 1) for: ",
           paste(row2[noClass], collapse = ", "))
    }
    message(sprintf("Class row: %d classes.", length(unique(classes[lipidCols]))))
  }

  # Sheet names come from the ISTD name; de-duplicate if cleaning collides.
  if (hasIstd) {
    groups$sheet_name <- cleanName(groups$istd_name)
    if (anyDuplicated(groups$sheet_name)) {
      groups$sheet_name <- make.unique(groups$sheet_name, sep = "_")
      groups$sheet_name <- substr(groups$sheet_name, 1, 31)
    }
  }

  # Sample names are used as written. runModac keys samples by name, so a
  # repeated or missing name would fail there instead - catch it here, where the
  # offending file is obvious.
  samples <- as.character(dat[[1]])
  if (anyDuplicated(samples)) {
    stop("Duplicate sample names in column 1: ",
         paste(unique(samples[duplicated(samples)]), collapse = ", "),
         ". Sample names must be unique.")
  }
  if (any(is.na(samples) | !nzchar(trimws(samples)))) {
    stop("Blank or missing sample name in column 1, row(s) ",
         paste(which(is.na(samples) | !nzchar(trimws(samples))) + nMeta + off, collapse = ", "),
         " of the input sheet.")
  }

  wbIstd <- if (writeIstd) openxlsx::createWorkbook() else NULL
  wbIqr  <- if (writeIqr)  openxlsx::createWorkbook() else NULL

  # Write one sheet; with classRow, the class row goes on row 1 above the header.
  writeSheet <- function(wb, sheetName, out, cls) {
    openxlsx::addWorksheet(wb, sheetName)
    start <- 1
    if (classRow) {
      openxlsx::writeData(wb, sheetName, as.data.frame(t(c(NA, cls))), colNames = FALSE)
      start <- 2
    }
    openxlsx::writeData(wb, sheetName, out, startRow = start, colNames = TRUE)
  }

  for (i in seq_len(if (hasIstd) nrow(groups) else 0)) {
    if (groups$n_lipids[i] < 1) next

    lipidCols <- groups$first[i]:groups$last[i]
    sheetName <- groups$sheet_name[i]

    # ISTD column goes last, matching what the normalization settings expect.
    block <- data.frame(dat[, lipidCols, drop = FALSE],
                        dat[, groups$istd_col[i], drop = FALSE],
                        check.names = FALSE, stringsAsFactors = FALSE)
    colnames(block) <- c(row2[lipidCols], groups$istd_name[i])

    lipidClasses <- if (classRow) classes[lipidCols] else NULL

    if (writeIstd) {
      out <- cbind(Sample.Name = samples, block, stringsAsFactors = FALSE)
      writeSheet(wbIstd, sheetName, out, c(lipidClasses, NA))   # ISTD column: no class
    }
    if (writeIqr && !classRow) {   # with the class row, the IQR workbook is split by class below
      out <- cbind(Sample.Name = samples,
                   block[, -ncol(block), drop = FALSE],
                   stringsAsFactors = FALSE)
      writeSheet(wbIqr, sheetName, out, lipidClasses)
    }

    message(sprintf("  [%2d] %-31s %3d lipids + 1 ISTD", i, sheetName, groups$n_lipids[i]))
  }

  # IQR workbook with the class row: one sheet per class (classes in order of first appearance)
  if (writeIqr && classRow) {
    clsList <- unique(classes[allLipidCols])
    clsSheets <- cleanName(clsList)
    if (anyDuplicated(clsSheets)) clsSheets <- substr(make.unique(clsSheets, sep = "_"), 1, 31)
    nPerClass <- sapply(clsList, function(cl) sum(classes[allLipidCols] == cl))
    if (any(nPerClass < 3)) {
      warning("Classes with fewer than 3 lipids in the IQR workbook (IQR on 1-2 values is degenerate; ",
              "2 lipids always become +/-1): ",
              paste0(clsList[nPerClass < 3], " (", nPerClass[nPerClass < 3], ")", collapse = ", "), call. = FALSE)
    }
    for (k in seq_along(clsList)) {
      cols <- allLipidCols[classes[allLipidCols] == clsList[k]]
      block <- data.frame(dat[, cols, drop = FALSE], check.names = FALSE, stringsAsFactors = FALSE)
      colnames(block) <- row2[cols]
      out <- cbind(Sample.Name = samples, block, stringsAsFactors = FALSE)
      writeSheet(wbIqr, clsSheets[k], out, classes[cols])
    }
    message(sprintf("IQR workbook: %d sheets, one per class.", length(clsList)))
  }

  if (writeIstd) {
    p <- file.path(outDir, istdFile)
    openxlsx::saveWorkbook(wbIstd, p, overwrite = TRUE)
    message("Wrote ", p)
  }
  if (writeIqr) {
    p <- file.path(outDir, iqrFile)
    openxlsx::saveWorkbook(wbIqr, p, overwrite = TRUE)
    message("Wrote ", p)
  }

  if (!hasIstd) groups <- NULL   # no ISTD groups; writeNormSettings() only needs them for "istd"
  invisible(groups)
}


# ---- normalization settings -------------------------------------------------

# Write the runModac "settings" workbooks for ISTD and IQR normalization.
#
# The ISTD settings sheet lists, for each split sheet, the position of that
# sheet's ISTD column. splitLipidomics() puts the ISTD last, so that position is
# n_lipids + 2 (sample-name column + lipids + the ISTD itself).
#
# groups   : the table returned by splitLipidomics()
# outDir   : directory for the settings workbooks (created if absent)
# methods  : which settings file(s) to write - "istd", "iqr", or both (default)
# cvCutoff : value for 'cv_cutoff_internal_standard' in the ISTD settings
writeNormSettings <- function(groups,
                              outDir,
                              methods = c("istd", "iqr"),
                              cvCutoff = 2,
                              istdFile = "settings-ISTD.xlsx",
                              iqrFile = "settings-IQR.xlsx",
                              inputSpace = "linear",
                              diffSpace = "log2") {

  methods <- checkMethods(methods)
  if (!requireNamespace("openxlsx", quietly = TRUE)) {
    stop("Package 'openxlsx' is required.")
  }
  if (!dir.exists(outDir)) dir.create(outDir, recursive = TRUE)

  # Row order matters: runModac reads the fixed settings block by position, so
  # the tab -> ISTD_column mapping must begin on row 11 (after 'tab' on row 10).
  base <- function(norm, cv) {
    data.frame(
      key   = c("padj_method", "padj_cutoff", "compute_log2fc", "linear_fc_cutoff",
                "QC_row", "cv_cutoff_internal_standard", "normalization",
                "input_data_space", "differential_analysis_space"),
      value = c(NA, NA, NA, NA, NA, cv, norm, inputSpace, diffSpace),
      stringsAsFactors = FALSE
    )
  }

  writeOne <- function(df, path) {
    wb <- openxlsx::createWorkbook()
    openxlsx::addWorksheet(wb, "settings")
    openxlsx::writeData(wb, "settings", df, colNames = FALSE)

    # The value column is character (it mixes text and numbers), so openxlsx
    # would store every cell as text. runModac does arithmetic on the numeric
    # settings directly, so rewrite those cells as real numbers.
    num <- suppressWarnings(as.numeric(df$value))
    for (r in which(!is.na(num))) {
      openxlsx::writeData(wb, "settings", num[r],
                          startRow = r, startCol = 2, colNames = FALSE)
    }

    openxlsx::saveWorkbook(wb, path, overwrite = TRUE)
    message("Wrote ", path)
  }

  written <- list()

  # IQR: settings block only.
  if ("iqr" %in% methods) {
    iqr <- rbind(base("iqr", NA),
                 data.frame(key = "tab", value = "ISTD_column", stringsAsFactors = FALSE))
    writeOne(iqr, file.path(outDir, iqrFile))
    written$iqr <- file.path(outDir, iqrFile)
  }

  # ISTD: settings block plus one row per sheet giving its ISTD column position.
  if ("istd" %in% methods) {
    if (is.null(groups$sheet_name)) {
      stop("'groups' has no 'sheet_name' column - pass the table returned by splitLipidomics().")
    }
    keep <- groups$n_lipids >= 1
    istd <- rbind(base("istd", cvCutoff),
                  data.frame(key = "tab", value = "ISTD_column", stringsAsFactors = FALSE),
                  data.frame(key   = groups$sheet_name[keep],
                             value = as.character(groups$n_lipids[keep] + 2L),
                             stringsAsFactors = FALSE))
    writeOne(istd, file.path(outDir, istdFile))
    written$istd <- file.path(outDir, istdFile)
  }

  invisible(written)
}


# ---- one-call convenience wrapper -------------------------------------------

# Split the export and write the matching settings file(s) in one call, so the
# requested methods stay in sync between the two steps.
#
# inputFile   : path to the source .xlsx
# splitDir    : directory for the split workbook(s)
# settingsDir : directory for the settings file(s) (defaults to splitDir)
# methods     : "istd", "iqr", or both (default)
# classRow    : TRUE if the export has the lipid class row on top (see header)
#
# The four *File arguments override the output filenames, for projects that name
# their inputs per request. Defaults match the underlying writers.
#
# returns (invisibly) the group table from splitLipidomics().
prepLipidomics <- function(inputFile,
                           splitDir,
                           settingsDir = splitDir,
                           methods = c("istd", "iqr"),
                           cvCutoff = 2,
                           sheet = 1,
                           classRow = FALSE,
                           splitIstdFile = "output_classes_split-ISTD.xlsx",
                           splitIqrFile = "output_classes_split-IQR.xlsx",
                           settingsIstdFile = "settings-ISTD.xlsx",
                           settingsIqrFile = "settings-IQR.xlsx") {

  methods <- checkMethods(methods)
  groups <- splitLipidomics(inputFile = inputFile,
                            outDir = splitDir,
                            methods = methods,
                            istdFile = splitIstdFile,
                            iqrFile = splitIqrFile,
                            sheet = sheet,
                            classRow = classRow)
  writeNormSettings(groups = groups,
                    outDir = settingsDir,
                    methods = methods,
                    cvCutoff = cvCutoff,
                    istdFile = settingsIstdFile,
                    iqrFile = settingsIqrFile)
  invisible(groups)
}
