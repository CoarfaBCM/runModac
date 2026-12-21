preProcess <- function(inputFile, comparisonsFile, outdir, scriptPath, samplesAreRows = T, replaceNA = NULL, replaceZeros = NULL, type = "metabolomics") {

  # targeted lipidomics: each sheet has a lipid class row above the header (from splitLipidomics.R)
  classRow <- type == "targeted-lipidomics"
  if (classRow && !samplesAreRows) {
    stop("type = 'targeted-lipidomics' requires samplesAreRows = TRUE (the layout splitLipidomics.R writes).")
  }
  qc_offset <- as.numeric(classRow) # QC_row counts the class row, so data rows start one row lower
  all.classes <- c()

  all.methods <- excel_sheets(inputFile)
  settings <- suppressMessages(data.frame(read_excel(comparisonsFile, trim_ws = T, sheet = "settings", n_max = 9, col_names = F), row.names = 1, check.rows = F))

  # optional HMDB ID row (samplesAreRows = TRUE) or column (FALSE), labelled "HMDB..." in its first cell;
  # all sheets or none. Not used with the lipid class row.
  source(paste0(scriptPath,"/featureIDs.R"))
  id.pos <- setNames(rep(0, length(all.methods)), all.methods)
  if (!classRow) {
    id.pos[] <- sapply(all.methods, function(m) findIdPosition(inputFile, m, samplesAreRows))
  }
  if (any(id.pos > 0) && !all(id.pos > 0)) {
    stop("HMDB IDs found in sheet(s) ", paste(all.methods[id.pos > 0], collapse = ", "),
         " but not in ", paste(all.methods[id.pos == 0], collapse = ", "), ". Either every sheet has the HMDB ID ",
         ifelse(samplesAreRows, "row", "column"), " or none does.")
  }
  if (any(id.pos > 0)) {
    print(cat("##### HMDB IDs found in", ifelse(samplesAreRows, "row", "column"), paste(unique(id.pos), collapse = "/"), "of each sheet #####\n"))
  }
  all.ids <- c()

  # samples listed in the comparison sheets (for the QC_row guard)
  comp.samples <- do.call(rbind, lapply(excel_sheets(comparisonsFile)[-1], function(s) {
    meta <- suppressMessages(read_excel(comparisonsFile, trim_ws = T, sheet = s, skip = 3))
    data.frame(sample = as.character(meta[[2]]), comparison = rep(s, nrow(meta)))
  }))
  normalization <- settings["normalization",1]
  input_space <- settings["input_data_space",1]
  diff_space <- settings["differential_analysis_space",1]
  
  log2TF <- input_space == "linear" & diff_space == "log2"
  linearTF <- input_space == "log2" & diff_space == "linear"
  
  all.exprs.norm <- list()
  all.exprs.raw <- list()
  all.istd <- c()
  all.cv <- c()
  all.qc.num <- c()
  
  print(cat("##### Normalization type:", normalization, "#####\n"))
  print(cat("##### Input data space:", input_space, "#####\n"))
  print(cat("##### Differential analysis space:", diff_space, "#####\n"))
  
  for (i in seq_along(all.methods)) {
    mymethod <- all.methods[i]
    print(cat("##### Processing method:", mymethod,"#####\n"))
    
    myoutdir <- paste(outdir,"QA_plots",sep = "/")
    
    # reading in expression data per method
    idpos <- id.pos[[mymethod]]
    sheet_offset <- qc_offset + (idpos > 0) # QC_row also counts the HMDB ID row/column
    if (idpos == 0) {
      inputdf <- suppressMessages(data.frame(read_excel(inputFile, trim_ws = T, sheet = mymethod, na = c("","N/A","NA"), skip = qc_offset), row.names = 1, check.rows = F, check.names = F))
    } else if (!samplesAreRows) {
      # ID column 1 or 2; the other of the two holds the metabolite names
      tempdf <- suppressMessages(read_excel(inputFile, trim_ws = T, sheet = mymethod, na = c("","N/A","NA")))
      ids <- setNames(as.character(tempdf[[idpos]]), as.character(tempdf[[3 - idpos]]))
      inputdf <- data.frame(tempdf[, -idpos], row.names = 1, check.rows = F, check.names = F)
      all.ids <- c(all.ids, ids)
    } else {
      # ID row 1 (names in row 2) or row 2 (names in row 1); the data starts at row 3 either way
      header <- names(suppressMessages(read_excel(inputFile, trim_ws = T, sheet = mymethod, skip = 2 - idpos, n_max = 0)))
      inputdf <- suppressMessages(data.frame(read_excel(inputFile, trim_ws = T, sheet = mymethod, na = c("","N/A","NA"), skip = 2, col_names = header), row.names = 1, check.rows = F, check.names = F))
      idrow <- suppressMessages(read_excel(inputFile, sheet = mymethod, col_names = FALSE, col_types = "text", skip = idpos - 1, n_max = 1))
      ids <- as.character(unlist(idrow[1, -1]))
      if (length(ids) != ncol(inputdf)) stop("Sheet '", mymethod, "': the HMDB ID row and the name row have different lengths.")
      all.ids <- c(all.ids, setNames(ids, colnames(inputdf)))
    }

    # reading the lipid class row (row 1) and keeping a lipid -> class map
    if (classRow) {
      sheetAll <- suppressMessages(read_excel(inputFile, sheet = mymethod, col_names = FALSE, col_types = "text"))
      if (!identical(as.character(unlist(sheetAll[2, -1])), colnames(inputdf))) {
        stop("Sheet '", mymethod, "': row 1 must be the lipid class row and row 2 the column names.")
      }
      cls <- setNames(as.character(unlist(sheetAll[1, -1])), colnames(inputdf))
      all.classes <- c(all.classes, cls[!is.na(cls)]) # ISTD columns have no class
    }

    if (!samplesAreRows) {
      inputdf <- data.frame(t(inputdf), check.rows = F, check.names = F)
    }
    
    # convert all columns to numeric
    inputdf[] <- lapply(inputdf, as.numeric)
    
    rawdf <- inputdf
    
    if(any(is.na(inputdf))) {
      if (!(is.null(replaceNA))) {
        print(cat("##### Replacing", sum(is.na(inputdf)),"NAs with", replaceNA,"#####\n"))
        inputdf[is.na(inputdf)] <- replaceNA 
      } else {
        cat("##### Data contains", sum(is.na(inputdf)),"NAs and replaceNA = NULL hence keeping all NAs as is. #####\n")
      }
    }
    
    if(any(inputdf == 0, na.rm = T)) {
      if (!(is.null(replaceZeros))) {
        print(cat("##### Replacing", sum(inputdf == 0, na.rm = TRUE),"zeros with", replaceZeros, "#####\n"))
        inputdf[!is.na(inputdf) & inputdf == 0] <- replaceZeros
      } else {
        cat("##### Data contains", sum(inputdf == 0, na.rm = TRUE),"Zeros and replaceZeros = NULL hence keeping all Zeros as is. #####\n")
      }
    }
    
    if (normalization == "none") {
      
      all.exprs.raw[[i]] <- rawdf
      
      # log2 transform
      if(log2TF){
        inputdf <- log2(inputdf)
      }
      
      #linear transform
      if(linearTF){
        inputdf <- 2^inputdf
      }
      
      all.exprs.norm[[i]] <- inputdf
      
      all.istd <- 0
      all.cv <- 0
      all.qc.num <- 0
    } else {
      # saving qc row start idx
      qc.idx <- as.numeric(settings["QC_row",1])-1-sheet_offset
      if (is.na(qc.idx) | qc.idx > nrow(inputdf)) {
        all.exprs.raw[[i]] <- rawdf
      } else {
        # QC_row guard: a sample treated as QC must not be one of the samples being compared
        qc.in.comp <- comp.samples[comp.samples$sample %in% rownames(inputdf)[qc.idx:nrow(inputdf)], , drop = F]
        if (nrow(qc.in.comp) > 0) {
          stop("Sheet '", mymethod, "': QC_row = ", settings["QC_row",1], " treats these samples as QC, but they are listed in the comparisons: ",
               paste0(qc.in.comp$sample, " (", qc.in.comp$comparison, ")", collapse = ", "),
               ". Check QC_row: the Excel row (column for transposed input) of the first QC sample, counting any class or HMDB ID row/column.")
        }
        all.exprs.raw[[i]] <- rawdf[-c(qc.idx:nrow(rawdf)),] 
      }
      
      if (normalization == "istd") {
        source(paste0(scriptPath,"/normISTD.R"))
        tempdf <- normISTD(inputdf = inputdf,
                           comparisonsFile = comparisonsFile,
                           myoutdir = myoutdir,
                           mymethod = mymethod,
                           qc_offset = sheet_offset)
        
        inputdf <- tempdf$data
        all.istd <- c(all.istd, tempdf$istd)
        all.cv <- c(all.cv, tempdf$cv)
        all.qc.num <- tempdf$qc_num
      }
      
      if (normalization == "iqr") {
        source(paste0(scriptPath,"/normIQR.R"))
        tempdf <- normIQR(inputdf = inputdf,
                          comparisonsFile = comparisonsFile,
                          qc_offset = sheet_offset)
        
        inputdf <- tempdf$data
        all.istd <- 0
        all.cv <- 0
        all.qc.num <- tempdf$qc_num
      }
      
      # Plotting QC samples
      
      # # OLD LIVER QC PLOTS CODE
      # temp <- pivot_longer(data.frame(feature=colnames(inputdf),t(inputdf[qc.idx:nrow(inputdf),])),cols = !feature, names_to = "sample")
      # myplot <- ggplot(temp, aes(x = feature, y = value, group = feature, colour = sample)) +
      #   geom_point(size = 2, alpha = 0.75) +
      #   scale_y_continuous(n.breaks = 25, labels = function(x) {
      #     scales::label_number_si(accuracy = 0.1)(x)
      #   }) +
      #   theme(axis.text.x = element_blank(),
      #         legend.position = "bottom",
      #         legend.box = "vertical",
      #         legend.margin = margin(),
      #         panel.grid.major = element_blank(),
      #         panel.grid.minor = element_blank(),
      #         panel.background = element_blank(),
      #         axis.line = element_line(colour = "black")) +
      #   labs(title = paste0(mymethod, " quality control distribution"), x = 'Compounds', y = 'Quality control')
      # 
      # pdf(paste(myoutdir,paste0("qc_dist_",mymethod,".pdf"),sep = "/"))
      # print(myplot)
      # dev.off()
      # 
      # jpeg(paste(myoutdir,paste0("qc_dist_",mymethod,".jpg"),sep = "/"))
      # print(myplot)
      # dev.off()
      # 
      # write.csv(myplot$data,
      #           paste(myoutdir,paste0("qc_dist_",mymethod,".csv"),sep = "/"),
      #           quote = F,
      #           row.names = F)
      
      if (is.na(qc.idx) | qc.idx > nrow(inputdf)) {
        all.exprs.norm[[i]] <- inputdf
      } else {
        temp <- data.frame(feature=colnames(inputdf),t(inputdf[qc.idx:nrow(inputdf),]), check.names = F)
        
        mar.def <- par()$mar
        
        pdf(paste(myoutdir,paste0("qc_dist_",mymethod,".pdf"),sep = "/"))
        par(mar = mar.def + c(5,0,-3,0))
        boxplot(temp[,-1], ylab="Relative abundance", las = 2, cex.axis = 0.8)
        dev.off()
        
        jpeg(paste(myoutdir,paste0("qc_dist_",mymethod,".jpg"),sep = "/"))
        par(mar = mar.def + c(5,0,-3,0))
        boxplot(temp[,-1], ylab="Relative abundance", las = 2, cex.axis = 0.8)
        dev.off()
        
        par(mar = mar.def)
        dev.off()
        
        # write.table(temp,
        #             paste(myoutdir,paste0("qc_dist_",mymethod,".xls"),sep = "/"),
        #             sep = "\t",
        #             quote = F,
        #             row.names = F)
        write.xlsx(temp,
                   file.path(myoutdir,paste0("qc_dist_",mymethod,".xlsx")),
                   rowNames = F,
                   overwrite = T)
        
        all.exprs.norm[[i]] <- inputdf[-c(qc.idx:nrow(inputdf)),,drop=F] #dropping QC samples
      }
    }
    
    pdf(paste0(myoutdir,"/boxplot_",mymethod,".pdf"))
    mar.def <- par()$mar
    par(mar = mar.def + c(5,0,-3,0))
    par(cex.axis=0.6)
    boxplot(t(all.exprs.norm[[i]]),
            ylab="Relative abundance",
            main=paste0("Comparison of samples (",mymethod,")"),
            las=2,
            outline = T)
    dev.off()
    
    jpeg(paste0(myoutdir,"/boxplot_",mymethod,".jpg"))
    par(mar = mar.def + c(5,0,-3,0))
    boxplot(t(all.exprs.norm[[i]]),
            ylab="Relative abundance",
            main=paste0("Comparison of samples (",mymethod,")"),
            las=2,
            outline = T)
    dev.off()
    
    par(mar = mar.def)
    dev.off()
  }
  
  # merging all methods
  exprsdf.raw <- Reduce(function(dtf1, dtf2) {
    ans <- merge(dtf1, dtf2, by = "row.names", all.x = TRUE)
    row.names(ans) <- ans[,"Row.names"]
    ans[,!names(ans) %in% "Row.names"]
  },
  all.exprs.raw)
  
  exprsdf.norm <- Reduce(function(dtf1, dtf2) {
    ans <- merge(dtf1, dtf2, by = "row.names", all.x = TRUE)
    row.names(ans) <- ans[,"Row.names"]
    ans[,!names(ans) %in% "Row.names"]
  },
  all.exprs.norm)
  
  exprsdf.raw <- data.frame(exprsdf.raw, check.rows = F, check.names = F)
  exprsdf.norm <- data.frame(exprsdf.norm, check.rows = F, check.names = F)
  
  print(cat("##### Total number of samples:", nrow(exprsdf.norm), "#####\n"))
  print(cat("##### Total number of features:", ncol(exprsdf.norm), "#####\n"))
  
  myoutdir <- paste(outdir,"report",sep = "/")
  
  # write.table(data.frame(ID=rownames(exprsdf.raw), exprsdf.raw, check.names = F), paste0(myoutdir,"/raw_data.xls"), quote = F, row.names = F, sep = "\t", col.names = T)
  # write.table(data.frame(ID=rownames(exprsdf.norm), exprsdf.norm, check.names = F), paste0(myoutdir,"/normalized_data.xls"), quote = F, row.names = F, sep = "\t", col.names = T)
  write.xlsx(data.frame(ID=rownames(exprsdf.raw), exprsdf.raw, check.names = F), paste0(myoutdir,"/raw_data.xlsx"), rowNames = F, colNames = T, overwrite = T)
  write.xlsx(data.frame(ID=rownames(exprsdf.norm), exprsdf.norm, check.names = F), paste0(myoutdir,"/normalized_data.xlsx"), rowNames = F, colNames = T, overwrite = T)
  
  return(list(raw = exprsdf.raw,
              norm=exprsdf.norm,
              istd = all.istd,
              cv = all.cv,
              qc_num = all.qc.num,
              methods = all.methods,
              classes = all.classes,
              ids = all.ids))
}