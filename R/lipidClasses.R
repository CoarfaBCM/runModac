# Class-wise analysis for targeted lipidomics (type = "targeted-lipidomics").
#
# For one comparison:
#   1. class value per sample = sum of the class's lipids present, taken in linear space
#      (2^x first when the analysis space is log2), then log2 again if the analysis space is log2
#   2. stats with the comparison's own test (myStatTest: t-test or ANOVA), FDR across classes
#   3. outputs in report/:
#        Report_classes_<test>_<comparison>.xlsx  (class, pval, fdr, fold changes)
#        boxplots_classes_<comparison>.pdf        (4 classes per page in a 2x2 grid, base R style like
#                                                  boxplots_features: groups, sample dots, p and FDR in the title)

lipidClassAnalysis <- function(exprs, # samples x lipids (normalized, this comparison's samples and lipids)
                               meta, # samples x group (column 1)
                               classes, # named vector: lipid -> class
                               test,
                               request.type,
                               comparison,
                               group.ctrl.test, # group order
                               group.colors, # same colors as the other plots
                               diff.space,
                               compute.log2fc,
                               normalization,
                               outdir, # report folder (with trailing "/")
                               scriptPath) {

  cls <- classes[colnames(exprs)]
  keep <- !is.na(cls)
  if (!any(keep)) {
    print(cat("##### No lipid classes for comparison", comparison, "- class analysis skipped #####\n"))
    return(invisible(NULL))
  }

  # 1. class value per sample: sum of the lipids present (NA if none is present)
  lineardf <- if (diff.space == "log2") 2^exprs else exprs
  classdf <- sapply(split(colnames(exprs)[keep], cls[keep]), function(cols) {
    x <- lineardf[, cols, drop = F]
    ifelse(rowSums(!is.na(x)) > 0, rowSums(x, na.rm = T), NA)
  })
  classdf <- matrix(classdf, nrow = nrow(exprs), dimnames = list(rownames(exprs), sort(unique(cls[keep]))))
  if (diff.space == "log2") {
    classdf <- log2(classdf)
  }
  classdf <- data.frame(classdf, check.names = F)

  # 2. stats: reuse myStatTest in a temporary folder and keep only its Report table
  tmpdir <- file.path(tempdir(), paste0("classes_", as.integer(Sys.time()), "_", sample.int(1e6, 1)))
  dir.create(tmpdir, recursive = T)
  source(paste0(scriptPath, "/myStatTest.R"))
  myStatTest(exprs = classdf,
             meta = meta,
             test = test,
             request.type = request.type,
             comparison = comparison,
             group.ctrl.test = group.ctrl.test,
             group.colors = group.colors,
             diff.space = diff.space,
             compute.log2fc = compute.log2fc,
             samplesAreRows = T,
             outdir = paste0(tmpdir, "/"))
  reportfile <- paste0(outdir, "Report_classes_", test, "_", comparison, ".xlsx")
  file.copy(file.path(tmpdir, paste0("Report_", test, "_", comparison, ".xlsx")), reportfile, overwrite = T)
  unlink(tmpdir, recursive = T)
  report <- read.xlsx(reportfile, check.names = F)

  # 3. one boxplot per class, 4 per page (2x2), in the style of the core's example
  if (normalization == "iqr") {
    ylab <- "Total IQR-normalized value"
  } else {
    ylab <- "Total relative abundance"
  }
  if (diff.space == "log2") {
    ylab <- paste(ylab, "(log2)")
  }
  fmt <- function(x) ifelse(is.na(x), "NA", ifelse(x < 1e-4, formatC(x, format = "e", digits = 2), formatC(x, format = "f", digits = 4)))

  # same base R style as the per-feature boxplots (myStatTest.R), plus sample dots and the p-value;
  # the y-axis covers every sample, so points the box hides as outliers stay visible
  # group labels at 45 degrees, with the bottom margin sized to the longest group name
  pdf(paste0(outdir, "boxplots_classes_", comparison, ".pdf"))
  par(mfrow = c(2, 2))
  par(cex.axis = 0.5)
  mai <- par("mai")
  mai[1] <- max(strwidth(group.ctrl.test, units = "inches", cex = par("cex.axis"))) * sin(pi / 4) + 0.2
  par(mai = mai)
  for (cl in colnames(classdf)) {
    group <- factor(meta[rownames(classdf), 1], levels = group.ctrl.test)
    value <- classdf[, cl]
    if (all(is.na(value))) next
    r <- report[report$ID == cl, ]
    par(cex.main = 0.7)
    par(cex.axis = 0.5)
    boxplot(value ~ group,
            col = group.colors,
            xlab = NULL,
            ylab = ylab,
            cex.lab = 0.7,
            main = paste0(cl, " (p = ", fmt(r$pval), ", FDR = ", round(r$fdr, 2), ")"),
            las = 2,
            outline = F,
            ylim = range(value, na.rm = T),
            xaxt = "n")
    axis(1, at = seq_along(group.ctrl.test), labels = FALSE)
    text(seq_along(group.ctrl.test), par("usr")[3] - 0.03 * diff(par("usr")[3:4]), labels = group.ctrl.test,
         srt = 45, adj = c(1, 1), xpd = TRUE, cex = par("cex.axis"))
    stripchart(value ~ group, vertical = T, method = "jitter", jitter = 0.08, pch = 16,
               col = adjustcolor("grey25", 0.7), add = T)
  }
  dev.off()

  print(cat("##### Lipid class analysis:", ncol(classdf), "classes written to Report_classes and boxplots_classes for", comparison, "#####\n"))
  invisible(report)
}
