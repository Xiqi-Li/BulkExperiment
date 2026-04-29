

#' BulkExperiment
#'
#' Create a BulkExperiment instance.
#'
#' @slot project character. project name, used for output directory.
#' @slot author character. author name.
#' @slot experiment_name character. experiment name, used for output directory.
#' @slot patient_info data.frame. patient information, must have unique Patient_ID column.
#' @slot sample_info data.frame. sample information. must have Patient_ID, unique Sample_ID column.
#' @slot columns_for_biofunctional_id character. columns used for uniquely identify samples.
#' @slot DNA_sequencing_assay RawAssay. DNA sequencing assay.
#' @slot RNA_sequencing_assay RawAssay. RNA sequencing assay.
#' @slot methylation_assay RawAssay. methylation assay.
#' @slot protein_assay RawAssay. protein assay.
#' @slot mdl_assay RawAssay. mdl assay.
#' @slot mIF_assay RawAssay. mIF assay.
#' @slot purity_assay DerivedAssay.  purity assay.
#' @slot snp_assay DerivedAssay.  snp assay.
#' @slot indel_assay DerivedAssay. indel assay
#' @slot snp_indel_assay DerivedAssay.  mutation(snp/indel) assay.
#' @slot clone_assay DerivedAssay. canopy clone assay.
#' @slot cnv_assay DerivedAssay. copy number(segment) assay (non-allelic; GISTIC2/exomeCN)
#' @slot allelic_cnv_assay DerivedAssay. allele-specific CN segments from Sequenza (long format; columns: Sample_ID, chromosome, start, end, segmean, CNt, A, B)
#' @slot arm_cn_assay DerivedAssay. arm-level CN matrix (wide format; rows = arms e.g. "1p","2q"; columns = Sample_IDs; values = weighted-mean CNt)
#' @slot mRNA_assay DerivedAssay. mRNA (gene expression) assay
#' @slot miRNA_assay DerivedAssay. miRNA assay.
#' @slot lncRNA_assay DerivedAssay. lncRNA assay.
#' @slot icf_assay DerivedAssay. immune cellular fraction(deconvolution) assay
#' @slot activity_assay DerivedAssay. protein activity assay.
#' @slot pathway_activity_assay DerivedAssay. pathway activity assay.
#' @slot tf_activity_assay DerivedAssay. transcription factor activity assay.
#' @slot lr_activity_assay DerivedAssay. ligand/receptor activity assay.
#' @slot gs_assay DerivedAssay.  geneset activity assay.
#' @slot ecotyper_assay DerivedAssay. EcoTyper ecotype and cell-state abundance assay.
#' @slot fusion_assay DerivedAssay. gene fusion assay.
#' @slot contingen_table data.frame. contingence table.
#' @slot meta_table data.frame.  meta tabel.
#' @slot activeassays_table data.frame. active assay table.
#' @slot compact logical. compact(sample containing all active assays) forms of experiment
#' @slot log character. any comment can be put in log.
#'
#' @return BulkExperiment instance
#' @export
#'

setClass(
  "BulkExperiment",
  slots = c(
    project = "character",
    author = "character",
    experiment_name = "character",
    patient_info = "data.frame",
    sample_info = "data.frame",
    columns_for_biofunctional_id = "character",
    DNA_sequencing_assay = "RawAssay",
    RNA_sequencing_assay = "RawAssay",
    methylation_assay = "RawAssay",
    protein_assay = "RawAssay",
    mdl_assay = "RawAssay",
    mIF_assay = "RawAssay",
    purity_assay = "DerivedAssay",
    snp_assay = "DerivedAssay",
    indel_assay = "DerivedAssay",
    snp_indel_assay = "DerivedAssay",
    clone_assay = "DerivedAssay",
    cnv_assay = "DerivedAssay",
    allelic_cnv_assay = "DerivedAssay",
    #allele-specific CN segments from Sequenza (long format)
    arm_cn_assay = "DerivedAssay",
    #arm-level CN matrix (wide format)
    mRNA_assay = "DerivedAssay",
    miRNA_assay = "DerivedAssay",
    lncRNA_assay = "DerivedAssay",
    icf_assay = "DerivedAssay",
    #immune cell fraction assay
    activity_assay = "DerivedAssay",
    #inferred protein activity assay
    pathway_activity_assay = "DerivedAssay",
    #pathway activity assay
    tf_activity_assay = "DerivedAssay",
    #transcript factor activity
    lr_activity_assay = "DerivedAssay",
    #ligand/receptor activity
    gs_assay = "DerivedAssay",
    #geneset score
    ecotyper_assay = "DerivedAssay",
    #EcoTyper ecotype/cell-state abundance assay
    fusion_assay = "DerivedAssay",
    contingen_table = "data.frame",
    meta_table = "data.frame",
    activeassays_table = "data.frame",
    compact = "logical",
    log = "character"
  ),

  prototype = list(
    project = "myproject",
    author = "",
    experiment_name = "mybulkexperiment",
    columns_for_biofunctional_id = c("Patient_ID", "Timepoint", "Tissuesite"),
    compact = F,
    log = ""
  ),

  validity = function(object) {
    patient_info_qualified = F
    sample_info_qualified = F
    if ("Patient_ID" %in% colnames(object@patient_info)) {
      patient_info_qualified = T
    } else{
      cat("patient_info must hold column named Patient_ID")
      return(FALSE)
    }


    if (all(
      c(
        "Patient_ID",
        "Sample_ID",
        "Assay",
        object@columns_for_biofunctional_id
      ) %in% colnames(object@sample_info)
    )) {
      sample_info_qualified = T
    } else{
      cat("sample_info not hold columns: ",
          paste(setdiff(
            c(
              "Patient_ID",
              "Sample_ID",
              "Assay",
              object@columns_for_biofunctional_id
            ),
            colnames(object@sample_info)
          ), collapse = ","),
          ".\n")
      return(FALSE)
    }

    if (patient_info_qualified & sample_info_qualified) {
      return(TRUE)
    }
  }
)

#' updateSampleLowExpressionPCT
#'
#' Calculate percentage of low-expressed gene to total genes for each sample.
#' Update sample information with them.
#'
#' @param obj BulkExperiment. a BulkExperiment instance.
#' @param low_expression_cutoff numeric. mRNA expression less than low_expression_cutoff will be regarded as low expression.
#' @param low_expression_pct_outlier_factor numeric. percentage of low expressed gene in total genes higher than low_expression_pct_outlier_factor times average will be regarded high low-expressed gene ratio sample.
#' @param library_factor numeric. if ratio of range of library for each sample more than library_factor, mRNA expression will be adjusted by each library size.
#' @param Estimate_ImmuneScore_cutoff character. functions used to get level used for split estimate immunescore into groups(High, Low)
#' @param log character. any comment can be put in log.
#'
#' @return BulkExperiment instance
#' @export
#'

setGeneric("updateSampleLowExpressionPCT", function(obj,
                                                    low_expression_cutoff = 1,
                                                    low_expression_pct_outlier_factor = 1.5,
                                                    library_factor = 1.1,
                                                    Estimate_ImmuneScore_cutoff = c("median", "mean"),
                                                    log = "update experiment sample_info based on mRNA_Assay. add low expression gene percentage, Estimate derived purity and immune scores.")
  standardGeneric("updateSampleLowExpressionPCT"))
setMethod("updateSampleLowExpressionPCT", "BulkExperiment", function(obj,
                                                                     low_expression_cutoff = 1,
                                                                     low_expression_pct_outlier_factor = 1.5,
                                                                     library_factor = 1.1,
                                                                     Estimate_ImmuneScore_cutoff = c("median", "mean"),
                                                                     log = "update experiment sample_info based on mRNA_Assay. add low expression gene percentage, Estimate derived purity and immune scores.") {
  Estimate_ImmuneScore_cutoff <- match.arg(Estimate_ImmuneScore_cutoff)
  if (!is.empty.data.frame(obj@mRNA_assay@assay_data)) {
    protein_expressions <- obj@mRNA_assay@assay_data
    # normalized by library size
    if (max(colSums(protein_expressions,na.rm=T)) > (library_factor * (min(colSums(protein_expressions,na.rm=T))))) {
      protein_expressions <-
        as.data.frame(t(
          t(protein_expressions) / sapply(protein_expressions, function(items){sum(items,na.rm=T)}) * mean(sapply(protein_expressions, function(items){sum(items,na.rm=T)}))
        ))
    }
    #calculate percentage of gene lowly expressed
    samples_pct_low_expression <-check_low_expression(
        protein_expressions,
        low_expression_cutoff = low_expression_cutoff,
        low_expression_pct_outlier_factor = low_expression_pct_outlier_factor
      )
    #estimate RNA purity
    estimate_res <-as.data.frame(t(
        immunedeconv::deconvolute_estimate(protein_expressions)
      ))

    mRNAsi_res<-predict_stemness(gene_expressions = protein_expressions,log=T,center=T,stemness_weights = biostudyresources::stemness_weights)

    if (!is.empty.data.frame(obj@mRNA_assay@assay_info)) {
      obj@mRNA_assay@assay_info[["PCT_low_expression"]] <- NA
      obj@mRNA_assay@assay_info[["Estimate_purity"]] <- NA
      obj@mRNA_assay@assay_info[["Estimate_StromalScore"]] <- NA
      obj@mRNA_assay@assay_info[["Estimate_ImmuneScore"]] <- NA
      obj@mRNA_assay@assay_info[["Estimate_ESTIMATEScore"]] <- NA
      obj@mRNA_assay@assay_info[["EISG"]] <- NA
      obj@mRNA_assay@assay_info[["mRNAsi"]]<-NA
      obj@mRNA_assay@assay_info[match(names(samples_pct_low_expression),
                                      obj@mRNA_assay@assay_info$Sample_ID), "PCT_low_expression"] <-
        samples_pct_low_expression
      obj@mRNA_assay@assay_info[match(rownames(estimate_res),
                                      obj@mRNA_assay@assay_info$Sample_ID), "Estimate_purity"] <-
        estimate_res[["TumorPurity"]]
      obj@mRNA_assay@assay_info[match(rownames(estimate_res),
                                      obj@mRNA_assay@assay_info$Sample_ID), "Estimate_StromalScore"] <-
        estimate_res[["StromalScore"]]
      obj@mRNA_assay@assay_info[match(rownames(estimate_res),
                                      obj@mRNA_assay@assay_info$Sample_ID), "Estimate_ImmuneScore"] <-
        estimate_res[["ImmuneScore"]]
      obj@mRNA_assay@assay_info[match(rownames(estimate_res),
                                      obj@mRNA_assay@assay_info$Sample_ID), "Estimate_ESTIMATEScore"] <-
        estimate_res[["ESTIMATEScore"]]
      obj@mRNA_assay@assay_info[match(names(mRNAsi_res),obj@mRNA_assay@assay_info$Sample_ID), "mRNAsi"] <-mRNAsi_res
      if (is.character(Estimate_ImmuneScore_cutoff)) {
        obj@mRNA_assay@assay_info[match(rownames(estimate_res),
                                        obj@mRNA_assay@assay_info$Sample_ID), "EISG"] <-
          as.character(cut(
            estimate_res[["ImmuneScore"]],
            c(
              -Inf,
              ifelse(
                Estimate_ImmuneScore_cutoff == "median",
                median(estimate_res[["ImmuneScore"]], na.rm = T),
                mean(estimate_res[["ImmuneScore"]], na.rm = T)
              ),
              Inf
            ),
            labels = c("Low", "High")
          ))
      } else {
        obj@mRNA_assay@assay_info[match(rownames(estimate_res),
                                        obj@mRNA_assay@assay_info$Sample_ID), "EISG"] <-
          as.character(cut(
            estimate_res[["ImmuneScore"]],
            c(-Inf, Estimate_ImmuneScore_cutoff, Inf),
            labels = c("Low", "High")
          ))
      }
    }

    obj@sample_info[["PCT_low_expression"]] <- NA
    obj@sample_info[["Estimate_purity"]] <- NA
    obj@sample_info[["Estimate_StromalScore"]] <- NA
    obj@sample_info[["Estimate_ImmuneScore"]] <- NA
    obj@sample_info[["Estimate_ESTIMATEScore"]] <- NA
    obj@sample_info[["EISG"]] <- NA
    obj@sample_info[["mRNAsi"]]<-NA
    obj@sample_info[match(names(samples_pct_low_expression),
                          obj@sample_info$Sample_ID), "PCT_low_expression"] <-
      samples_pct_low_expression
    obj@sample_info[match(rownames(estimate_res), obj@sample_info$Sample_ID), "Estimate_purity"] <-
      estimate_res[["TumorPurity"]]
    obj@sample_info[match(rownames(estimate_res), obj@sample_info$Sample_ID), "Estimate_StromalScore"] <-
      estimate_res[["StromalScore"]]
    obj@sample_info[match(rownames(estimate_res), obj@sample_info$Sample_ID), "Estimate_ImmuneScore"] <-
      estimate_res[["ImmuneScore"]]
    obj@sample_info[match(rownames(estimate_res), obj@sample_info$Sample_ID), "Estimate_ESTIMATEScore"] <-
      estimate_res[["ESTIMATEScore"]]
    obj@sample_info[match(names(mRNAsi_res), obj@sample_info$Sample_ID), "mRNAsi"] <-mRNAsi_res
    if (is.character(Estimate_ImmuneScore_cutoff)) {
      obj@sample_info[match(rownames(estimate_res), obj@sample_info$Sample_ID), "EISG"] <-
        as.character(cut(
          estimate_res[["ImmuneScore"]],
          c(
            -Inf,
            ifelse(
              Estimate_ImmuneScore_cutoff == "median",
              median(estimate_res[["ImmuneScore"]], na.rm = T),
              mean(estimate_res[["ImmuneScore"]], na.rm = T)
            ),
            Inf
          ),
          labels = c("Low", "High")
        ))
    } else {
      obj@sample_info[match(rownames(estimate_res), obj@sample_info$Sample_ID), "EISG"] <-
        as.character(cut(
          estimate_res[["ImmuneScore"]],
          c(-Inf, Estimate_ImmuneScore_cutoff, Inf),
          labels = c("Low", "High")
        ))
    }
  }

  obj@log <- paste(obj@log, "\n\n", Sys.time(), ";\n\t", log, sep = "")
  return(obj)
})

#' updateSamplePurity
#'
#' update sample information with purity assay data.
#'
#' @param obj BulkExperient. BulkExperiment instance.
#' @param log character.any comment can be put in log.
#'
#' @return BulkExperiment instance.
#' @export
#'

setGeneric("updateSamplePurity", function(obj, log = "update experiment sample_info based on Purity_Assay. add DNA based cellular purity.")
  standardGeneric("updateSamplePurity"))
setMethod("updateSamplePurity", "BulkExperiment", function(obj, log = "update experiment sample_info based on Purity_Assay. add NA based cellular purity.") {
  if (!is.empty.data.frame(obj@purity_assay@assay_data)) {
    obj@sample_info <-
      merge(obj@sample_info,
            obj@purity_assay@assay_data,
            by = "Sample_ID",
            all.x = T)
  }

  obj@log <- paste(obj@log, "\n\n", Sys.time(), ";\n\t", log, sep = "")
  return(obj)
})

#' updateProcessedmRNA
#'
#' Correct mRNA experession by library size if needed.
#' Filter low expressed genes.
#' Filter samples with high percentage of low-expressed gene.
#' Log2 transformation.
#' Batch effect removed.
#'
#' @param obj BulkExperiment. BulkExperiment instance.
#' @param correct_library logic. correct mRNA expression by library size or not.
#' @param library_factor numeric. if ratio of range of library for each sample more than library_factor, mRNA expression will be adjusted by each library size.
#' @param log2 logic. log2 transformation of mRNA or not.
#' @param filter_low_expression logic. filter low-expressed gene or not.
#' @param low_expression_cutoff numeric. mRNA expression less than low_expression_cutoff will be regarded as low expression.
#' @param sample_pct_low_expression numeric. threshold for filter samples with percentage of low-expressed gene.
#' @param batch_factors characters. columns from sample information, suspected batch effect factor, determined by algorithm automatically later.
#' @param forced_batch_factor logic. for small cohort, columns from sample information, forced as batch effect factor.
#' @param batch_pvalue_cutoff numeric. fish test p value less than the value will be regarded as batch factor.
#' @param remove_batch logic. remove batch effect or not.
#' @param remove_batch_method character. method used for batch effect removing, such as limma, combat.
#' @multiple_batch_factor_method character.method used for deal with multiple batch factor.
#' @param log character.any comment can be put in log.
#'
#' @return BulkExperiment instance
#' @export
#'

setGeneric("updateProcessedmRNA", function(obj,
                                           correct_library = T,
                                           library_factor = 1.1,
                                           log2 = T,
                                           filter_low_expression = T,
                                           low_expression_cutoff = 1,
                                           sample_pct_low_expression = 0.5,
                                           batch_factors=NULL,
                                           forced_batch_factor=NULL,
                                           batch_pvalue_cutoff = 0.05,
                                           remove_batch = T,
                                           remove_batch_method = c("limma", "combat"),
                                           multiple_batch_factor_method=c("iterative","combined"),
                                           log = "process mRNA, correct library size,log, filter and remove batch effects if exists.")
           standardGeneric("updateProcessedmRNA"))
setMethod("updateProcessedmRNA", "BulkExperiment", function(obj,
                                                            correct_library = T,
                                                            library_factor = 1.1,
                                                            log2 = T,
                                                            filter_low_expression = T,
                                                            low_expression_cutoff = 1,
                                                            sample_pct_low_expression = 0.5,
                                                            batch_factors=NULL,
                                                            forced_batch_factor=NULL,
                                                            batch_pvalue_cutoff = 0.05,
                                                            remove_batch = T,
                                                            remove_batch_method = c("limma", "combat"),
                                                            multiple_batch_factor_method=c("iterative","combined"),
                                                            log = "process mRNA, correct library size,log, filter and remove batch effects if exists.") {
  remove_batch_method = match.arg(remove_batch_method)
  multiple_batch_factor_method<-match.arg(multiple_batch_factor_method)
  obj@mRNA_assay@source_assay = obj@mRNA_assay
  if (!is.empty.data.frame(obj@mRNA_assay@assay_data)) {
    expressions <- obj@mRNA_assay@assay_data
    sample_info <-
      obj@sample_info[match(colnames(expressions), obj@sample_info[["Sample_ID"]]), ]
    assertthat::are_equal(sample_info[["Sample_ID"]], colnames(expressions))
    # check library size
    if (correct_library) {
      if (max(colSums(expressions,na.rm=T)) > (library_factor * (min(colSums(expressions,na.rm=T))))) {
        expressions <-
          as.data.frame(t(
            t(expressions) / sapply(expressions, function(items){sum(items,na.rm=T)}) * mean(sapply(expressions, function(items){sum(items,na.rm=T)}))
          ))
        cat("correct by library size!\n")
      }
    }


    #filter low expressions genes
    if (filter_low_expression) {
      expressions <-
        expressions[rowSums(expressions < low_expression_cutoff) < (sample_pct_low_expression *
                                                                      ncol(expressions)), ]
      cat("filter low expression genes!\n")
    }


    #log2 transformation
    if (log2) {
      expressions <- log2(expressions + 1)
      cat("log2 transformation of gene expressions.\n")
    }

    #check batch effects
    if (!is.null(batch_factors)) {
      uns_expressions <-
        prepare_unsupervised_data(
          expressions,
          method = "GUMBEL",
          gumbel_p_cutoff = 0.1,
          remove_outlier = T
        )
      estimates <- estimate_bestNumberofClusters(uns_expressions)
      numberofcluster <- estimates$Best.NumberofCluster
      costom_umap_config <- umap::umap.defaults
      costom_umap_config$n_components <- 30
      umap_res <-
        umap::umap(scale(t(uns_expressions)), config = costom_umap_config)
      reduced_expressions <- t(umap_res$layout)
      assertthat::are_equal(colnames(reduced_expressions),
                            colnames(uns_expressions))
      clusters <-
        paste("Cluster_",
              kmeans(t(reduced_expressions), centers = numberofcluster)$cluster,
              sep = "")
      batch_factors_ <- NULL
      has_batcheffects <- F
      for (batch_factor in batch_factors) {
        if (length(unique(sample_info[[batch_factor]])) == 1) {
          next
        } else {
          if(nrow(sample_info)<50){
            test <- fisher.test(table(sample_info[[batch_factor]], clusters))
          } else {
            test<-chisq.test(table(sample_info[[batch_factor]], clusters))
          }
          if (test$p.value <= batch_pvalue_cutoff) {
            has_batcheffects = T
            batch_factors_ <- c(batch_factors_, batch_factor)
            cat(
              "There may be batch effects from",
              batch_factor,
              ", base on pvalue cutoff",
              batch_pvalue_cutoff,
              "!\n\n"
            )
          }
        }
      }

      if (!is.null(forced_batch_factor)) {
        batch_factors_ <- unique(c(batch_factors_, forced_batch_factor))
        has_batcheffects = T
      }
      dir.create(file.path(obj@project, "BE_output"), recursive = T)
      if (length(batch_factors_) == 1) {
        batcheffects <- sample_info[, batch_factors_]
        unsupervised_analysis(uns_expressions,
                              labels = batcheffects)
      } else if (length(batch_factors_) > 1) {
        if(multiple_batch_factor_method=="iterative"){
          dat<-na.omit(t(scale(t(uns_expressions))))
          umap_res<-do.call(umap::umap,c(list(d=t(dat),config = umap::umap.defaults)))
          layout<-data.frame(umap_res$layout)
          colnames(layout)<-c("L1","L2")
          assertthat::are_equal(rownames(layout),sample_info$Sample_ID )

          layout<-cbind(layout,sample_info[batch_factors_])

          umap_plots<-lapply(batch_factors_,function(bf_){data_<-data.frame(layout[,c("L1","L2")],bf=layout[[bf_]]);ggplot2::ggplot(data=data_,mapping = ggplot2::aes(x=L1,y=L2,col=bf))+ggplot2::geom_point()+ggplot2::labs(title=paste("UMAP",utiltools::col_label(bf_),"Plot"),color=utiltools::col_label(bf_))})
          tiff(
            filename = file.path(
              obj@project,
              "BE_output",
              "before_BE_unsupervised_cluster.tiff"
            ),
            width = 12,
            height = 8,
            units = "in",
            res = 300,
            compression = "lzw"
          )
          ggpubr::ggarrange(plotlist=umap_plots)
          dev.off()

        } else {
          batcheffects <-do.call(paste, c(sample_info[, batch_factors_], list(sep = ":")))
          tiff(
            filename = file.path(
              obj@project,
              "BE_output",
              "before_BE_unsupervised_cluster.tiff"
            ),
            width = 12,
            height = 8,
            units = "in",
            res = 300,
            compression = "lzw"
          )
          unsupervised_analysis(uns_expressions,
                                labels = batcheffects)
          dev.off()
        }

      } else {
        tiff(
          filename = file.path(
            obj@project,
            "BE_output",
            "before_BE_unsupervised_cluster.tiff"
          ),
          width = 12,
          height = 8,
          units = "in",
          res = 300,
          compression = "lzw"
        )
        unsupervised_analysis(uns_expressions,
                              labels = sample_info[[batch_factor]])
        dev.off()
      }

      if (has_batcheffects) {
        umap_config=umap::umap.defaults
        if (remove_batch_method == "limma") {
          rbe_expressions <- removeBatchEffect(expressions, batch = batcheffects)
          uns_limma_rbe_expressions <-
            prepare_unsupervised_data(
              rbe_expressions,
              method = "GUMBEL",
              gumbel_p_cutoff = 0.1,
              remove_outlier = T
            )
          tiff(
            filename = file.path(
              obj@project,
              "BE_output",
              "limma_removebatcheffects_unsupervised_cluster.tiff"
            ),
            width = 12,
            height = 8,
            units = "in",
            res = 300,
            compression = "lzw"
          )
          umap_config$n_neighbors = 3
          unsupervised_analysis(uns_limma_rbe_expressions,
                                labels = batcheffects,
                                umap_config = umap::umap_config)
          dev.off()
          cat("remove batch effects with limma!\n")
        }
        if (remove_batch_method == "combat") {
          expressions_<-expressions
          if(multiple_batch_factor_method=="iterative"){
            for(batch_factor_ in batch_factors_){
              expressions_<-sva::ComBat(expressions_,batch=sample_info[[batch_factor_]])
            }
            rbe_expressions<-expressions_
          } else {
            rbe_expressions <- sva::ComBat(expressions, batch = batcheffects)
          }
          uns_combat_rbe_expressions <-
            prepare_unsupervised_data(
              rbe_expressions,
              method = "GUMBEL",
              gumbel_p_cutoff = 0.1,
              remove_outlier = T
            )

          umap_config$n_neighbors = 3
          if(multiple_batch_factor_method=="iterative"){
            dat<-na.omit(t(scale(t(uns_combat_rbe_expressions))))
            umap_res<-do.call(umap::umap,c(list(d=t(dat),config = umap::umap.defaults)))
            layout<-data.frame(umap_res$layout)
            colnames(layout)<-c("L1","L2")
            assertthat::are_equal(rownames(layout),sample_info$Sample_ID )

            layout<-cbind(layout,sample_info[batch_factors_])

            umap_plots<-lapply(batch_factors_,function(bf_){data_<-data.frame(layout[,c("L1","L2")],bf=layout[[bf_]]);ggplot2::ggplot(data=data_,mapping = ggplot2::aes(x=L1,y=L2,col=bf))+ggplot2::geom_point()+ggplot2::labs(title=paste("UMAP",utiltools::col_label(bf_),"Plot"),color=utiltools::col_label(bf_))})
            tiff(
              filename = file.path(
                obj@project,
                "BE_output",
                "combat_removebatcheffects_qualified_set_unsupervised_cluster.tiff"
              ),
              width = 12,
              height = 8,
              units = "in",
              res = 300,
              compression = "lzw"
            )
            ggpubr::ggarrange(plotlist=umap_plots)
            dev.off()

          } else {
            tiff(
              filename = file.path(
                obj@project,
                "BE_output",
                "combat_removebatcheffects_qualified_set_unsupervised_cluster.tiff"
              ),
              width = 12,
              height = 8,
              units = "in",
              res = 300,
              compression = "lzw"
            )
            unsupervised_analysis(uns_combat_rbe_expressions,
                                  labels = batcheffects,
                                  umap_config = umap::umap_config)
            dev.off()
          }
          cat("remove batch effects with combat!\n")
        }
        obj@mRNA_assay@assay_data <- as.data.frame(rbe_expressions)
        obj@log <- paste(obj@log, "\n\n", Sys.time(), ";\n\t", log, sep =
                           "")
        obj@log <-
          paste(
            obj@log,
            "\n\n",
            Sys.time(),
            ";\n\t",
            "remove batch effects with ",
            remove_batch_method,
            ".\n",
            sep = ""
          )
      } else {
        obj@mRNA_assay@assay_data <- expressions
        obj@log <- paste(obj@log, "\n\n", Sys.time(), ";\n\t", log, sep =
                           "")
        obj@log <-
          paste(obj@log,
                "\n\n",
                Sys.time(),
                ";\n\t",
                "no need to remove batch effects.\n",
                sep = "")
      }
    } else {
      obj@mRNA_assay@assay_data <- expressions
      obj@log <- paste(obj@log, "\n\n", Sys.time(), ";\n\t", log, sep =
                         "")
      obj@log <-
        paste(obj@log,
              "\n\n",
              Sys.time(),
              ";\n\t",
              "no need to remove batch effects.\n",
              sep = "")
    }
  }
  obj@mRNA_assay@assay_type = "Processed"
  return(obj)
})

#' updateProcessedSNP
#'
#' filter SNPs according to various setting
#'
#' @param obj BulkExperiment. BulkExperiment instance.
#' @param traced_columns character. string vectors, default c("Sample_ID","gene","type","chr","start","end"),used for removing dupicated snv annotations

#' @param low_purity_filter logic. default TRUE, remove low purity sample or keep
#' @param low_purity_samples character. string vector, list of samples with low purity

#' @param exonutronly_filter logic. default TRUE, keep only snv located in exon, utr or not
#' @param keep character. string vector, default c("exonic","exonic;splicing","splicing","UTR3","UTR5","UTR5;UTR3"), list snv locus (column func.knowngene) to keep

#' @param off_target_filter logic. default TRUE, remove off-target snv or not
#' @param intervals GenomicRanges.providing the targeted regions information

#' @param germline_filter logic. default TRUE, remove germline snv or not
#' @param cutoff_n_vaf numeric. defalut 0.01, cutoff for normal variant allele fraction

#' @param treat_known_cancer_gene_specially logic. defalut TRUE, split known cancer genes and treat differently
#' @param known_cancer_genes character. string vector, list of cancer gene names
#' @param special_mutect_genes character. string vector, list of genes whose snv not through filter sets

#' @param mapping_quality_filter logic. default TRUE, remove low mapping quality snv or not
#' @param cutoff_mq numeric. default 30, cuttoff for maximal mapping quality of reads

#' @param statistical_filter logic.default TRUE, remove snv not passing proportional test or not
#' @param cutoff_prop_test_p numeric. default 0.01, cutoff for proportial test pvalue

#' @param tumor_f_filter logic. default TRUE, remove snv with low tumor fraction or not
#' @param cutoff_tumor_f numeric. default 0.0, cufoff for tumor fraction

#' @param tumor_coverage_filter logic. default TRUE, remove snv with low tumor coverage or not
#' @param cutoff_t_coverage numeric. default 10, cutoff for tumor coverage (column t_alt+ column t_ref)

#' @param normal_coverage_filter logic. default TRUE, remove snv with low normal coverage or not
#' @param cutoff_n_coverage numeric. default 10, cutoff for normal coverage (column n_alt+ column n_ref)

#' @param lodt_filter logic. default TRUE, remove snv with low log likelyhood of tumor event or not
#' @param cutoff_lodt numeric. default 6.3, cutoff for number of log likelyhood of tumor event

#' @param consistent_mutect_statistic_filter logic. default TRUE, remove snv failed to pass consistency statistical test (binom test)
#' @param mutect_for_consistent_statistic data.frame. containing gene,number of snv, number of samples (columns: gene,n_pindel,n_sample), used for binom test with targeted snv
#' @param cutoff_binom_pval numeric. default 0.05, cutoff for binom test pvalue

#' @param description_file character.default description.txt, file name for deposit of information of each operation (filter sets)
#' @param save_traced_mutect logic. default TRUE, save traced_mutect_file
#'
#' @param traced_mutect_file character.default traced_pindel.txt, file name for deposit results after each operation (filter sets) if save_traced_mutect=TRUE
#' @param log character.any comment can be put in log.
#'
#' @return BulkExperiment instance.
#' @export
#'

setGeneric("updateProcessedSNP", function(obj,
                                          traced_columns = c("Sample_ID", "gene", "type", "chrom", "start", "end"),
                                          low_purity_filter = T,
                                          low_purity_samples,
                                          exonutronly_filter = T,
                                          keep = c("exonic",
                                                   "exonic;splicing",
                                                   "splicing",
                                                   "UTR3",
                                                   "UTR5",
                                                   "UTR5;UTR3"),
                                          off_target_filter = T,
                                          intervals = intervals,
                                          germline_filter = T,
                                          cutoff_n_vaf = 0.01,
                                          treat_known_cancer_gene_specially =
                                            T,
                                          known_cancer_genes = c("TP53", "GNA11", "GNAQ"),
                                          special_mutect_genes = c(),
                                          mapping_quality_filter = T,
                                          cutoff_mq = 30,
                                          statistical_filter = T,
                                          cutoff_prop_test_p = 0.01,
                                          tumor_f_filter = T,
                                          cutoff_tumor_f = 0,
                                          tumor_coverage_filter = T,
                                          cutoff_t_coverage = 10,
                                          normal_coverage_filter = T,
                                          cutoff_n_coverage = 10,
                                          lodt_filter = T,
                                          cutoff_lodt = 6.3,
                                          consistent_mutect_statistic_filter =
                                            T,
                                          mutect_for_consistent_statistic = NA,
                                          cutoff_binom_pval = 0.05,
                                          description_file = "description.txt",
                                          save_traced_mutect = TRUE,
                                          traced_mutect_file = "traced_mutect.txt",
                                          log = "process SNPs, filter positive SNPs.")
           standardGeneric("updateProcessedSNP"))
setMethod("updateProcessedSNP", "BulkExperiment", function(obj,
                                                           traced_columns = c("Sample_ID", "gene", "type", "chrom", "start", "end"),
                                                           low_purity_filter =
                                                             T,
                                                           low_purity_samples,
                                                           exonutronly_filter =
                                                             T,
                                                           keep = c("exonic",
                                                                    "exonic;splicing",
                                                                    "splicing",
                                                                    "UTR3",
                                                                    "UTR5",
                                                                    "UTR5;UTR3"),
                                                           off_target_filter =
                                                             T,
                                                           intervals = intervals,
                                                           germline_filter = T,
                                                           cutoff_n_vaf = 0.01,
                                                           treat_known_cancer_gene_specially =
                                                             T,
                                                           known_cancer_genes = c("TP53", "GNA11", "GNAQ"),
                                                           special_mutect_genes = c(),
                                                           mapping_quality_filter =
                                                             T,
                                                           cutoff_mq = 30,
                                                           statistical_filter =
                                                             T,
                                                           cutoff_prop_test_p = 0.01,
                                                           tumor_f_filter = T,
                                                           cutoff_tumor_f = 0,
                                                           tumor_coverage_filter =
                                                             T,
                                                           cutoff_t_coverage = 10,
                                                           normal_coverage_filter =
                                                             T,
                                                           cutoff_n_coverage = 10,
                                                           lodt_filter = T,
                                                           cutoff_lodt = 6.3,
                                                           consistent_mutect_statistic_filter =
                                                             T,
                                                           mutect_for_consistent_statistic = NA,
                                                           cutoff_binom_pval = 0.05,
                                                           description_file =
                                                             "description.txt",
                                                           save_traced_mutect =
                                                             TRUE,
                                                           traced_mutect_file = "traced_mutect.txt",
                                                           log = "process SNPs, filter positive SNPs.") {
  obj@snp_assay@source_assay = obj@snp_assay

  obj@snp_assay@assay_data = filter_mutects(
    obj@snp_assay@assay_data,
    traced_columns = traced_columns,
    low_purity_filter = low_purity_filter,
    low_purity_samples = low_purity_samples,
    exonutronly_filter = exonutronly_filter,
    keep = keep,
    off_target_filter = off_target_filter,
    intervals = intervals,
    germline_filter = germline_filter,
    cutoff_n_vaf = cutoff_n_vaf,
    treat_known_cancer_gene_specially =
      treat_known_cancer_gene_specially,
    known_cancer_genes = known_cancer_genes,
    special_mutect_genes = special_mutect_genes,
    mapping_quality_filter = mapping_quality_filter,
    cutoff_mq = cutoff_mq,
    statistical_filter = statistical_filter,
    cutoff_prop_test_p = cutoff_prop_test_p,
    tumor_f_filter = tumor_f_filter,
    cutoff_tumor_f = cutoff_tumor_f,
    tumor_coverage_filter = tumor_coverage_filter,
    cutoff_t_coverage = cutoff_t_coverage,
    normal_coverage_filter = normal_coverage_filter,
    cutoff_n_coverage = cutoff_n_coverage,
    lodt_filter = lodt_filter,
    cutoff_lodt = cutoff_lodt,
    consistent_mutect_statistic_filter =
      consistent_mutect_statistic_filter,
    mutect_for_consistent_statistic = mutect_for_consistent_statistic,
    cutoff_binom_pval = cutoff_binom_pval,
    save_traced_mutect = save_traced_mutect,
    description_file = description_file,
    traced_mutect_file = traced_mutect_file
  )

  obj@log <- paste(obj@log, "\n\n", Sys.time(), ";\n\t", log, sep = "")
  obj@snp_assay@assay_type = "Processed"
  return(obj)
})



#' updateProcessedINDEL
#'
#' filter indels
#'
#' @param obj BulkExperiment. BulkExperiment instance.
#' @param traced_columns character. string vectors, default c("Sample_ID","gene","type","chr","start","end"),used for removing dupicated pindel annotations

#' @param low_purity_filter logic. default TRUE, remove low purity sample or keep
#' @param low_purity_samples character. string vector, list of samples with low purity

#' @param exonutronly_filter logic. default TRUE, keep only pindels located in exon, utr or not
#' @param keep  character. default c("exonic","exonic;splicing","splicing","UTR3","UTR5","UTR5;UTR3"), list pindel locus (column func.knowngene) to keep

#' @param remove_td_filter  logic. default TRUE, remove tandem duplicated or not

#' @param td_coverage_filter  logic. default TRUE, remove low coverage tandom duplicate
#' @param cutoff_td_coverage  numeric. default 1.5, cutoff for ratio of tandem duplicate to average genome coverage

#' @param off_target_filter  logic. default TRUE, remove off-target pindels or not
#' @param intervals GenomicRanges.providing the targeted regions information

#' @param germline_filter  logic. default TRUE, remove germline pindels or not
#' @param cutoff_n_vaf  numeric. defalut 0.01, cutoff for normal variant allele fraction

#' @param treat_known_cancer_gene_specially  logic. defalut TRUE, split known cancer genes and treat differently
#' @param known_cancer_genes  character. list of cancer gene names
#' @param special_pindel_genes  character. list of genes whose pindel no through filter sets

#' @param mapping_quality_filter  logic. default TRUE, remove low mapping quality pindels or not
#' @param cutoff_mq  numeric. default 25, cuttoff for averaged mapping quality of anchor reads

#' @param statistical_filter  logic.default TRUE, remove pindels not passing proportional test or not
#' @param cutoff_prop_test_p numeric. default 0.01, cutoff for proportial test pvalue

#' @param t_vaf_filter  logic. default TRUE, remove pindels with low tumor variant allele fraction or not
#' @param cutoff_t_vaf  numeric. default 0.0, cutoff for tumor variant allele fraction

#' @param tumor_f_filter  logic. default TRUE, remove pindels with low tumor fraction or not
#' @param cutoff_tumor_f numeric. default 0.0, cufoff for tumor fraction

#' @param deletion_length_filter  logic. defalut TRUE, remove too long deletions or not
#' @param cutoff_d_length  numeric. default 1000, cutoff for deletion length

#' @param insertion_length_filter  logic. defalut TRUE, remove too short insertions or not
#' @param cutoff_i_length  numeric. default 6, cutoff for insertiontion length

#' @param tumor_coverage_filter  logic. default TRUE, remove pindels with low tumor coverage or not
#' @param cutoff_t_coverage  numeric. default 10, cutoff for tumor coverage (column t_alt+ column t_ref)

#' @param normal_coverage_filter  logic. default TRUE, remove pindels with low normal coverage or not
#' @param cutoff_n_coverage  numeric. default 10, cutoff for normal coverage (column n_alt+ column n_ref)

#' @param support_filter  logic. default TRUE, remove pindels with low support reads or not
#' @param cutoff_support  numeric. default 3, cutoff for number of support reads

#' @param homopolymer_filter  logic.default TRUE, remove pindels with too many homopolymer or not
#' @param maxn_homopolymer numeric. default 6, allowed maximal numer of homopolymer

#' @param repeat_pindel_filter  logic.default TRUE, remove repeated pindels or not
#' @param cutoff_repeat  numeric. default 2, cutoff for repeating frequency

#' @param consistent_pindel_statistic_filter  logic. default TRUE, remove pindels failed to pass consistency statistical test (binom test)
#' @param pindel_for_consistent_statistic data.frame. containing gene,number of pindels, number of samples (columns: gene,n_pindel,n_sample), used for binom test with targeted pindels
#' @param cutoff_binom_pval  numeric. default 0.05, cutoff for binom test pvalue

#' @param description_file character.default description.txt, file name for deposit of information of each operation (filter sets)
#' @param save_traced_pindel logistic. default TRUE, save traced_pindel_file
#' @param traced_pindel_file character. default traced_pindel.txt, file name for deposit results after each operation (filter sets) if save_traced_pindel=TRUE

#' @param log  character.any comment can be put in log.
#'
#' @return BulkExperiment instance
#' @export
#'

setGeneric("updateProcessedINDEL", function(obj,
                                            traced_columns = c("Sample_ID", "gene", "type", "chrom", "start", "end"),
                                            low_purity_filter = T,
                                            low_purity_samples,
                                            exonutronly_filter = T,
                                            keep = c("exonic",
                                                     "exonic;splicing",
                                                     "splicing",
                                                     "UTR3",
                                                     "UTR5",
                                                     "UTR5;UTR3"),
                                            remove_td_filter = T,
                                            td_coverage_filter = T,
                                            cutoff_td_coverage = 1.5,
                                            off_target_filter = T,
                                            intervals = intervals,
                                            germline_filter = T,
                                            cutoff_n_vaf = 0.01,
                                            treat_known_cancer_gene_specially =
                                              T,
                                            known_cancer_genes = c("TP53", "GNA11", "GNAQ"),
                                            special_pindel_genes = c("BAP1", "PRKDC"),
                                            mapping_quality_filter = T,
                                            cutoff_mq = 25,
                                            statistical_filter = T,
                                            cutoff_prop_test_p = 0.01,
                                            t_vaf_filter = T,
                                            cutoff_t_vaf = 0.0,
                                            tumor_f_filter = T,
                                            cutoff_tumor_f = 0,
                                            deletion_length_filter = T,
                                            cutoff_d_length = 1000,
                                            insertion_length_filter = T,
                                            cutoff_i_length = 6,
                                            tumor_coverage_filter = T,
                                            cutoff_t_coverage = 10,
                                            normal_coverage_filter = T,
                                            cutoff_n_coverage = 10,
                                            support_filter = T,
                                            cutoff_support = 3,
                                            homopolymer_filter = T,
                                            maxn_homopolymer = 6,
                                            repeat_pindel_filter = T,
                                            cutoff_repeat = 2,
                                            consistent_pindel_statistic_filter =
                                              T,
                                            pindel_for_consistent_statistic = NA,
                                            cutoff_binom_pval = 0.05,
                                            description_file = "description.txt",
                                            save_traced_pindel = T,
                                            traced_pindel_file = "traced_pindel.txt",
                                            log = "process INDELs, filter positive INDELs.")
           standardGeneric("updateProcessedINDEL"))
setMethod("updateProcessedINDEL", "BulkExperiment", function(obj,
                                                             traced_columns =
                                                               c("Sample_ID", "gene", "type", "chrom", "start", "end"),
                                                             low_purity_filter =
                                                               T,
                                                             low_purity_samples,
                                                             exonutronly_filter =
                                                               T,
                                                             keep = c("exonic",
                                                                      "exonic;splicing",
                                                                      "splicing",
                                                                      "UTR3",
                                                                      "UTR5",
                                                                      "UTR5;UTR3"),
                                                             remove_td_filter =
                                                               T,
                                                             td_coverage_filter =
                                                               T,
                                                             cutoff_td_coverage = 1.5,
                                                             off_target_filter =
                                                               T,
                                                             intervals = intervals,
                                                             germline_filter =
                                                               T,
                                                             cutoff_n_vaf = 0.01,
                                                             treat_known_cancer_gene_specially =
                                                               T,
                                                             known_cancer_genes = c("TP53", "GNA11", "GNAQ"),
                                                             special_pindel_genes = c("BAP1", "PRKDC"),
                                                             mapping_quality_filter =
                                                               T,
                                                             cutoff_mq = 25,
                                                             statistical_filter =
                                                               T,
                                                             cutoff_prop_test_p = 0.01,
                                                             t_vaf_filter = T,
                                                             cutoff_t_vaf = 0.0,
                                                             tumor_f_filter =
                                                               T,
                                                             cutoff_tumor_f = 0,
                                                             deletion_length_filter =
                                                               T,
                                                             cutoff_d_length = 1000,
                                                             insertion_length_filter =
                                                               T,
                                                             cutoff_i_length = 6,
                                                             tumor_coverage_filter =
                                                               T,
                                                             cutoff_t_coverage = 10,
                                                             normal_coverage_filter =
                                                               T,
                                                             cutoff_n_coverage = 10,
                                                             support_filter =
                                                               T,
                                                             cutoff_support = 3,
                                                             homopolymer_filter =
                                                               T,
                                                             maxn_homopolymer = 6,
                                                             repeat_pindel_filter =
                                                               T,
                                                             cutoff_repeat = 2,
                                                             consistent_pindel_statistic_filter =
                                                               T,
                                                             pindel_for_consistent_statistic = NA,
                                                             cutoff_binom_pval = 0.05,
                                                             description_file =
                                                               "description.txt",
                                                             save_traced_pindel =
                                                               T,
                                                             traced_pindel_file = "traced_pindel.txt",
                                                             log = "process SNPs, filter positive INDELs.") {
  obj@indel_assay@source_assay = obj@indel_assay

  obj@indel_assay@assay_data = filter_pindels(
    obj@indel_assay@assay_data,
    traced_columns = traced_columns,
    low_purity_filter = low_purity_filter,
    low_purity_samples = low_purity_samples,
    exonutronly_filter = exonutronly_filter,
    keep = keep,
    remove_td_filter = remove_td_filter,
    td_coverage_filter = td_coverage_filter,
    cutoff_td_coverage = cutoff_td_coverage,
    off_target_filter = off_target_filter,
    intervals = intervals,
    germline_filter = germline_filter,
    cutoff_n_vaf = cutoff_n_vaf,
    treat_known_cancer_gene_specially =
      treat_known_cancer_gene_specially,
    known_cancer_genes = known_cancer_genes,
    special_pindel_genes = special_pindel_genes,
    mapping_quality_filter = mapping_quality_filter,
    cutoff_mq = cutoff_mq,
    statistical_filter = statistical_filter,
    cutoff_prop_test_p = cutoff_prop_test_p,
    t_vaf_filter = t_vaf_filter,
    cutoff_t_vaf = cutoff_t_vaf,
    tumor_f_filter = tumor_f_filter,
    cutoff_tumor_f = cutoff_tumor_f,
    deletion_length_filter = deletion_length_filter,
    cutoff_d_length = cutoff_d_length,
    insertion_length_filter = insertion_length_filter,
    cutoff_i_length = cutoff_i_length,
    tumor_coverage_filter = tumor_coverage_filter,
    cutoff_t_coverage = cutoff_t_coverage,
    normal_coverage_filter = normal_coverage_filter,
    cutoff_n_coverage = cutoff_n_coverage,
    support_filter = support_filter,
    cutoff_support = cutoff_support,
    homopolymer_filter = homopolymer_filter,
    maxn_homopolymer = maxn_homopolymer,
    repeat_pindel_filter = repeat_pindel_filter,
    cutoff_repeat = cutoff_repeat,
    consistent_pindel_statistic_filter =
      consistent_pindel_statistic_filter,
    pindel_for_consistent_statistic = pindel_for_consistent_statistic,
    cutoff_binom_pval = cutoff_binom_pval,
    save_traced_pindel = save_traced_pindel,
    description_file = description_file,
    traced_pindel_file = traced_pindel_file
  )

  obj@log <- paste(obj@log, "\n\n", Sys.time(), ";\n\t", log, sep = "")
  obj@indel_assay@assay_type = "Processed"
  return(obj)
})


#' updateProcessedSNPINDEL
#'
#' transform and format SNP/indel for further use of mutsig2cv, maftools or pyNBS.
#'
#' @param obj BulkExperiment. BulkExperiment instance.
#' @param target character. transformation for targetted tools.
#' @param msc_snp_conversion_dict character. named character vector, snp conversion dictionary for mutsig2cv.
#' @param msc_indel_conversion_dict  character. named character vector, indel conversion dictionary for mutsig2cv.
#' @param maftools_mutation_conversion_dict character. named character vector, snp conversion dictionary for maftools.
#' @param pynbs_nonSilent_variant_classication character. nonSilent variant classification for pyNBS.
#' @param log  character.any comment can be put in log.
#'
#' @return BulkExperiment instance
#' @export
#'

setGeneric("updateProcessedSNPINDEL", function(obj,
                                               target = c("mutsig2cv", "maftools", "pynbs"),
                                               msc_snp_conversion_dict,
                                               msc_indel_conversion_dict,
                                               maftools_mutation_conversion_dict,
                                               pynbs_nonSilent_variant_classication,
                                               log = "process snps and indels, convert them into mutsig2cv, maftools and pynbs compatible format.")
  standardGeneric("updateProcessedSNPINDEL"))
setMethod("updateProcessedSNPINDEL", "BulkExperiment", function(obj,
                                                                target = c("mutsig2cv", "maftools", "pynbs"),
                                                                msc_snp_conversion_dict,
                                                                msc_indel_conversion_dict,
                                                                maftools_mutation_conversion_dict,
                                                                pynbs_nonSilent_variant_classication,
                                                                log = "process snps and indels, convert them into mutsig2cv, maftools and pynbs compatible format.") {
  obj@snp_indel_assay@source_assay = obj@snp_indel_assay
  obj@snp_indel_assay@assay_data <-
    convert_mutations(
      obj@snp_indel_assay@assay_data,
      target = target,
      msc_snp_conversion_dict = msc_snp_conversion_dict,
      msc_indel_conversion_dict = msc_indel_conversion_dict,
      maftools_mutation_conversion_dict = maftools_mutation_conversion_dict,
      pynbs_nonSilent_variant_classication = pynbs_nonSilent_variant_classication
    )

  obj@log <- paste(obj@log, "\n\n", Sys.time(), ";\n\t", log, sep = "")
  obj@snp_indel_assay@sample_id_column <- "Tumor_Sample_Barcode"
  obj@snp_indel_assay@assay_type = "Processed"
  return(obj)
})


#' updateProcessedCNV
#'
#' transform CNV with isar for Gistic2.
#'
#' @param obj BulkExperiment. BulkExperiment instance
#' @param log  character.any comment can be put in log.
#'
#' @return BulkExperiment instance
#' @export
#'

setGeneric("updateProcessedCNV", function(obj, log = "process copynumber, transform copynumber with isar.")
  standardGeneric("updateProcessedCNV"))
setMethod("updateProcessedCNV", "BulkExperiment", function(obj, log = "process copynumber, transform copynumber with isar") {
  stopifnot("Purity should be provided!" = !is.empty.data.frame(obj@purity_assay@assay_data))
  obj@cnv_assay@source_assay = obj@cnv_assay
  purities <- obj@purity_assay@assay_data
  segments <- obj@cnv_assay@assay_data

  segments <-
    lapply(unique(segments[[obj@cnv_assay@sample_id_column]]), function(samp) {
      segments_ <-
        segments[segments[[obj@cnv_assay@sample_id_column]] == samp, ]
      segments_$segmean <-
        isar_transform(
          as.numeric(segments_$segmean),
          purity = purities$cellularity[match(samp, purities[["Sample_ID"]])],
          ploidy =  purities$ploidy[match(samp, purities[["Sample_ID"]])]
        )

      return(segments_)
    })
  segments <- do.call(rbind, segments)
  obj@cnv_assay@assay_data <- segments
  obj@log <- paste(obj@log, "\n\n", Sys.time(), ";\n\t", log, sep = "")
  obj@cnv_assay@assay_type = "Processed"
  return(obj)
})



#' updateICFAssay
#'
#' calculate immune cell fraction with multiple deconvolution algorithm or signatures.
#' consensus immune cell fraction was averaged.
#'
#' @param obj  BulkExperiment. BulkExperiment instance
#' @param methods character.  immune deconvolution methods.
#' @param background_noise numeric. immune cell fraction less than value will be regarded as noise.
#' @param tcga_cancertype character. a parameter passed to TME.
#' @param celltype_mapping data.frame. mapping from method specific cell type to consensus cell type.
#' @param bindea_reference data.frame. signature from bindea paper.
#' @param cibersort_reference data.frame. signature from cobersort.
#' @param danaher_reference data.frame. signature from danaher paper.
#' @param davoli_reference data.frame. signature from davoli paper.
#' @param deconseq_reference data.frame. signature from deconseq.
#' @param log  character.any comment can be put in log.
#'
#' @return BulkExperiment instance
#' @export
#'

setGeneric("updateICFAssay", function(obj,
                                      methods = c("abis", "bindea", "cibersort", "consensustme", "danaher", "davoli", "dcq",
                                                 "deconseq", "epic", "ImmuCellAI", "mcpcounter", "quantiseq", "timer", "xcell"),
                                      background_noise = 0.00001,
                                      tcga_cancertype,
                                      celltype_mapping,
                                      bindea_reference,
                                      cibersort_reference,
                                      danaher_reference,
                                      davoli_reference,
                                      deconseq_reference,
                                      log = "update immune cellular fraction assay based on mRNA assay.")
  standardGeneric("updateICFAssay"))
setMethod("updateICFAssay", "BulkExperiment", function(obj,
                                                       methods = c("abis", "bindea", "cibersort", "consensustme", "danaher", "davoli", "dcq",
                                                                   "deconseq", "epic", "ImmuCellAI", "mcpcounter", "quantiseq", "timer", "xcell"),
                                                       background_noise = 0.00001,
                                                       tcga_cancertype,
                                                       celltype_mapping,
                                                       bindea_reference,
                                                       cibersort_reference,
                                                       danaher_reference,
                                                       davoli_reference,
                                                       deconseq_reference,
                                                       log = "update immune cellular fraction assay based on mRNA assay.") {
  obj@icf_assay <- obj@mRNA_assay
  obj@icf_assay@assay_name="icf_assay"
  obj@icf_assay@source_assay = obj@mRNA_assay
  if (obj@mRNA_assay@assay_type == "Derived") {
    expressions <- obj@mRNA_assay@assay_data
  }
  if (obj@mRNA_assay@assay_type == "Processed") {
    expressions <- obj@mRNA_assay@assay_data ^ 2 - 1
    expressions<-expressions[complete.cases(expressions),,drop=F]
  }

  icf <-
    consensus_immunedeconvolute(
      expressions,
      methods=methods,
      celltype_mapping = celltype_mapping,
      bindea_reference = bindea_reference,
      cibersort_reference = cibersort_reference,
      consensustme_indication = tcga_cancertype,
      danaher_reference = danaher_reference,
      davoli_reference = davoli_reference,
      deconseq_reference = cibersort_reference,
      timer_indication = tcga_cancertype,
      background_noise = background_noise
    )
  icf_consensus <- as.data.frame(icf$consensus)
  icf_consensus <- icf_consensus[!is.na(icf_consensus$cell_type), ]
  icf_consensus <- set_column_as_rownames(icf_consensus, "cell_type")
  obj@icf_assay@assay_data <- icf_consensus
  obj@icf_assay@assay_type = "Derived"
  attr(obj@icf_assay, "icf") <- icf
  obj@icf_assay@log <- paste(obj@icf_assay@log, "\n\n", Sys.time(), ";\n\t", log, sep = "")
  return(obj)
})


#' updateActivityAssay
#'
#' calculate protein activity based on targeted response gene expression using regulator/target network
#'
#' @param obj  BulkExperiment. BulkExperiment instance.
#' @param regulator_target_net data.frame. containing Regulator, target and weight(MoA).
#' @param source_col character. Regulator column from regulator_target_net.
#' @param target_col character. target column from regulator_target_net.
#' @param mor_col character. weight column from regulator_target_net.
#' @param methods character. methods used for calculation of protein activity, such as "run_mdt","run_mlm","run_udt","run_ulm","run_wmean","run_wsum,"run_viper","run_consensus"
#' @param log   character.any comment can be put in log.
#'
#' @return BulkExperiment instance
#' @export
#'

setGeneric("updateActivityAssay", function(obj,
                                           regulator_target_net = NULL,
                                           source_col = "Regulator",
                                           target_col = "Target",
                                           mor_col = "MoA",
                                           methods = "run_viper",
                                           log = "update inferred protein activity assay based on mRNA assay.")
  standardGeneric("updateActivityAssay"))
setMethod("updateActivityAssay", "BulkExperiment", function(obj,
                                                            regulator_target_net = NULL,
                                                            source_col = "Regulator",
                                                            target_col = "Target",
                                                            mor_col = "MoA",
                                                            methods = "run_viper",
                                                            log = "update inferred protein activity assay based on mRNA assay.") {
  require(decoupleR)
  obj@activity_assay <- obj@mRNA_assay
  obj@activity_assay@source_assay = obj@mRNA_assay
  if (obj@mRNA_assay@assay_type == "Derived") {
    expressions <- log2(obj@mRNA_assay@assay_data + 1)
  }
  if (obj@mRNA_assay@assay_type == "Processed") {
    expressions <- obj@mRNA_assay@assay_data
  }

  decoupleR_env <- pkgload::pkg_env("decoupleR")
  if ((length(methods) == 1) & (methods != "run_consensus")) {
    if (methods != "run_viper") {
      if (methods %in% c("run_aucell", "run_fgsea", "run_gsva", "run_ora")) {
        activities <-
          decoupleR_env[[methods]](expressions,
                                   regulator_target_net,
                                   .source = source_col,
                                   .target = target_col)
      } else if (methods %in% c("run_mdt",
                                "run_mlm",
                                "run_udt",
                                "run_ulm",
                                "run_wmean",
                                "run_wsum")) {
        activities <-
          decoupleR_env[[methods]](
            expressions,
            regulator_target_net,
            .source = source_col,
            .target = target_col,
            .mor = mor_col
          )
      }
      activities <- activities %>%
        pivot_wider(
          id_cols = 'source',
          names_from = 'condition',
          values_from = 'score'
        ) %>%
        column_to_rownames('source')
    }
    if (methods == "run_viper") {
      ids <-
        AnnotationDbi::mapIds(org.Hs.eg.db,
                              rownames(expressions),
                              "ENTREZID",
                              "SYMBOL")
      ids <- na.omit(ids)
      expr <- expressions[names(ids), ]
      rownames(expr) <- unname(ids)
      activities <-
        viper::viper(
          expr,
          list(
            regulonblca,
            regulonbrca,
            reguloncesc,
            reguloncoad,
            regulonesca,
            regulongbm,
            regulonhnsc,
            regulonkirc,
            regulonkirp,
            regulonlaml,
            regulonlihc,
            regulonluad,
            regulonlusc,
            regulonnet,
            regulonov,
            regulonpaad,
            regulonpcpg,
            regulonprad,
            regulonread,
            regulonsarc,
            regulonstad,
            regulontgct,
            regulonthca,
            regulonthym,
            regulonucec
          )
        )
      symbols <-
        AnnotationDbi::mapIds(org.Hs.eg.db,
                              rownames(activities),
                              "SYMBOL",
                              "ENTREZID")
      activities <- activities[names(symbols), ]
      rownames(activities) <- unname(symbols)
      activities <- as.data.frame(activities)
      # browser()
    }
  } else{
    if (methods == "run_consensus") {
      activities <-
        decouple(expressions,
                 regulator_target_net,
                 .source = source_col,
                 .target = target_col)
    } else {
      activities <-
        decouple(
          expressions,
          regulator_target_net,
          .source = source_col,
          .target = target_col,
          statistics = methods
        )
    }
    # Transform to matrix
    activities <- activities %>%
      filter(statistic == 'consensus') %>%
      pivot_wider_profile(id_cols = "source",
                          names_from = "condition",
                          values_from = "score")
  }

  obj@activity_assay@assay_data <- activities
  obj@activity_assay@assay_type = "Derived"
  obj@log <- paste(obj@log, "\n\n", Sys.time(), ";\n\t", log, sep = "")
  return(obj)
})

#' updatePathwayActivityAssay
#'
#' calculate pathway activity based on targeted response gene expression using regulator/target network
#'
#' @param obj  BulkExperiment. BulkExperiment instance.
#' @param pathway_target_net data.frame. containing source, target and weight.
#' @param source_col character. Regulator column from regulator_target_net.
#' @param target_col character. target column from regulator_target_net.
#' @param mor_col character. weight column from regulator_target_net.
#' @param methods character. methods used for calculation of protein activity, such as "run_mdt","run_mlm","run_udt","run_ulm","run_wmean","run_wsum,"run_viper","run_consensus"
#' @param log   character.any comment can be put in log.
#'
#' @return BulkExperiment instance
#' @export
#'

setGeneric("updatePathwayActivityAssay", function(obj,
                                                  pathway_target_net = NULL,
                                                  source_col = "source",
                                                  target_col = "target",
                                                  mor_col = "weight",
                                                  methods = "run_viper",
                                                  log = "update inferred pathway activity assay based on mRNA assay.")
  standardGeneric("updatePathwayActivityAssay"))
setMethod("updatePathwayActivityAssay", "BulkExperiment", function(obj,
                                                                   pathway_target_net = NULL,
                                                                   source_col = "source",
                                                                   target_col = "target",
                                                                   mor_col = "weight",
                                                                   methods = "run_viper",
                                                                   log = "update inferred pathway activity assay based on mRNA assay.") {
  require(decoupleR)
  require(progeny)
  obj@pathway_activity_assay <- obj@mRNA_assay
  obj@pathway_activity_assay@source_assay = obj@mRNA_assay
  if (obj@mRNA_assay@assay_type == "Derived") {
    expressions <- log2(obj@mRNA_assay@assay_data + 1)
  }
  if (obj@mRNA_assay@assay_type == "Processed") {
    expressions <- obj@mRNA_assay@assay_data
  }
  decoupleR_env <- pkgload::pkg_env("decoupleR")
  if ((length(methods) == 1) & (methods != "run_consensus")) {
    if (methods != "progeny") {
      if (methods %in% c("run_aucell", "run_fgsea", "run_gsva", "run_ora")) {
        activities <-
          decoupleR_env[[methods]](expressions,
                                   regulator_target_net,
                                   .source = source_col,
                                   .target = target_col)
      } else if (methods %in% c(
        "run_mdt",
        "run_mlm",
        "run_udt",
        "run_ulm",
        "run_wmean",
        "run_wsum",
        "run_viper"
      )) {
        activities <-
          decoupleR_env[[methods]](
            expressions,
            regulator_target_net,
            .source = source_col,
            .target = target_col,
            .mor = mor_col
          )
      }
      activities <- activities %>%
        pivot_wider(
          id_cols = 'source',
          names_from = 'condition',
          values_from = 'score'
        ) %>%
        column_to_rownames('source')
    } else{
      activities <-
        as.data.frame(progeny::progeny(
          as.matrix(expressions),
          scale = T,
          organism = 'Human',
          top = 100,
          perm = 1000
        ))
    }
  } else{
    if (methods == "run_consensus") {
      activities <-
        decouple(expressions,
                 regulator_target_net,
                 .source = source_col,
                 .target = target_col)
    } else {
      activities <-
        decouple(
          expressions,
          regulator_target_net,
          .source = source_col,
          .target = target_col,
          statistics = methods
        )
    }
    # Transform to matrix
    activities <- activities %>%
      filter(statistic == 'consensus') %>%
      pivot_wider_profile(id_cols = "source",
                          names_from = "condition",
                          values_from = "score")
  }

  obj@pathway_activity_assay@assay_data <- activities
  obj@pathway_activity_assay@assay_type = "Derived"
  obj@log <- paste(obj@log, "\n\n", Sys.time(), ";\n\t", log, sep = "")
  return(obj)
})


#' updateLRActivityAssay
#'
#' calculate ligand/recptor activity based on inferred L/R pathway using ligand/receptor pair database
#'
#' @param obj  BulkExperiment. BulkExperiment instance.
#' @param minimal_count numeric. minimal mRNA expression less than value will be regarded as low expression
#' @param plot_folder character. folder used for storage of plot
#' @param qval_cutoff numeric. target pathway q value higher than value will be excluded
#' @param log   character.any comment can be put in log.
#'
#' @return BulkExperiment instance
#' @export
#'

setGeneric("updateLRActivityAssay", function(obj,
                                             minimal_count = 1,
                                             plot_folder = "./",
                                             qval_cutoff = 0.01,
                                             log = "update inferred ligand/receptor activity assay based on mRNA assay.")
  standardGeneric("updateLRActivityAssay"))
setMethod("updateLRActivityAssay", "BulkExperiment", function(obj,
                                                              minimal_count = 1,
                                                              plot_folder = "./",
                                                              qval_cutoff = 0.01,
                                                              log = "update inferred ligand/receptor activity assay based on mRNA assay.") {
  require(BulkSignalR)
  obj@lr_activity_assay <- obj@mRNA_assay
  obj@lr_activity_assay@assay_name="lr_activity_assay"
  obj@lr_activity_assay@source_assay = obj@mRNA_assay
  if (obj@mRNA_assay@assay_type == "Derived") {
    expressions <- log2(obj@mRNA_assay@assay_data + 1)
  }
  if (obj@mRNA_assay@assay_type == "Processed") {
    expressions <- obj@mRNA_assay@assay_data
    expressions<-expressions[complete.cases(expressions),,drop=F]
   # vars<-apply(expressions,1,var)
  #  expressions<-expressions[vars>0.1,]
  }
 #browser()
  n.proc <- parallel::detectCores()-1
  cl <- parallel::makeCluster(n.proc)
  doParallel::registerDoParallel(cl)

  bsrdm <-
    BulkSignalR::prepareDataset(counts = expressions,
                   log.transformed = T,
                   min.count = 1)
  bsrdm <-
    BulkSignalR::learnParameters(bsrdm,
                    plot.folder = plot_folder,
                    filename = obj@experiment_name)
  bsrinf <- BulkSignalR::initialInference(bsrdm)
  bsrinf.redBP  <- BulkSignalR::reduceToBestPathway(bsrinf)
  bsrsig.redBP <-
    BulkSignalR::getLRGeneSignatures(bsrinf.redBP, qval.thres = qval_cutoff)
  scoresLR <-
    as.data.frame(BulkSignalR::scoreLRGeneSignatures(bsrdm, bsrsig.redBP, name.by.pathway =
                                          FALSE))

  obj@lr_activity_assay@assay_data <- scoresLR
  obj@lr_activity_assay@assay_type = "Derived"
  obj@log <- paste(obj@log, "\n\n", Sys.time(), ";\n\t", log, sep = "")
  parallel::stopCluster(cl)
  return(obj)
})



#' updateSignatureActivityAssay
#'
#' calculate signature activity based on weighted/nonweighted source/target signature
#'
#' @param obj  BulkExperiment. BulkExperiment instance.
#' @param assay character. assay name.
#' @param net data.frame. containing source, target and weight.
#' @param source_col character. Regulator column from regulator_target_net.
#' @param target_col character. target column from regulator_target_net.
#' @param mor_col character. weight column from regulator_target_net.
#' @param methods character. methods used for calculation of protein activity, such as"run_aucell","run_fgsea","run_gsva","run_ora", "run_mdt","run_mlm","run_udt","run_ulm","run_wmean","run_wsum,"run_viper","run_consensus"
#' @param log   character.any comment can be put in log.
#'
#' @return BulkExperiment instance
#' @export
#'

setGeneric("updateSignatureActivityAssay", function(obj,
                                                    assay,
                                                    net = NULL,
                                                    source_col = "source",
                                                    target_col = "target",
                                                    mor_col = "weight",
                                                    methods = "viper",
                                                    log = "update inferred signature activity assay based on mRNA assay.")
  standardGeneric("updateSignatureActivityAssay"))
setMethod("updateSignatureActivityAssay", "BulkExperiment", function(obj,
                                                                     assay,
                                                                     net = NULL,
                                                                     source_col = "source",
                                                                     target_col = "target",
                                                                     mor_col = "weight",
                                                                     methods = "viper",
                                                                     log = "update inferred signature activity assay based on mRNA assay.") {
  slot(obj, assay) <- obj@mRNA_assay
  slot(obj, assay)@assay_name=assay
  slot(obj, assay)@source_assay = obj@mRNA_assay
  if (obj@mRNA_assay@assay_type == "Derived") {
    expressions <- log2(obj@mRNA_assay@assay_data + 1)
  }
  if (obj@mRNA_assay@assay_type == "Processed") {
    expressions <- obj@mRNA_assay@assay_data
    expressions<-expressions[complete.cases(expressions),,drop=F]
  }

  decoupleR_env <- pkgload::pkg_env("decoupleR")
  if ((length(methods) == 1) & (methods != "run_consensus")) {
    if (methods == "progeny") {
      activities <-
        as.data.frame(t(
          progeny::progeny(
            as.matrix(expressions),
            scale = T,
            organism = 'Human',
            top = 100,
            perm = 1000
          )
        ))
      colnames(activities) <- colnames(expressions)
    } else if (methods == "viper") {
      ids <-
        AnnotationDbi::mapIds(org.Hs.eg.db,
                              rownames(expressions),
                              "ENTREZID",
                              "SYMBOL")
      ids <- na.omit(ids)
      expr <- expressions[names(ids), ]
      rownames(expr) <- unname(ids)
      activities <-
        viper::viper(
          expr,
          list(
            aracne.networks::regulonblca,
            aracne.networks::regulonbrca,
            aracne.networks::reguloncesc,
            aracne.networks::reguloncoad,
            aracne.networks::regulonesca,
            aracne.networks::regulongbm,
            aracne.networks::regulonhnsc,
            aracne.networks::regulonkirc,
            aracne.networks::regulonkirp,
            aracne.networks::regulonlaml,
            aracne.networks::regulonlihc,
            aracne.networks::regulonluad,
            aracne.networks::regulonlusc,
            aracne.networks::regulonnet,
            aracne.networks::regulonov,
            aracne.networks::regulonpaad,
            aracne.networks::regulonpcpg,
            aracne.networks::regulonprad,
            aracne.networks::regulonread,
            aracne.networks::regulonsarc,
            aracne.networks::regulonstad,
            aracne.networks::regulontgct,
            aracne.networks::regulonthca,
            aracne.networks::regulonthym,
            aracne.networks::regulonucec
          )
        )
      symbols <-
        AnnotationDbi::mapIds(org.Hs.eg.db::org.Hs.eg.db,
                              rownames(activities),
                              "SYMBOL",
                              "ENTREZID")
      activities <- activities[names(symbols), ]
      rownames(activities) <- unname(symbols)
      activities <- as.data.frame(activities)
    } else {
      {
        if (methods %in% c("run_aucell", "run_fgsea", "run_gsva", "run_ora")) {
          activities <-
            decoupleR_env[[methods]](expressions,
                                     net,
                                     .source = source_col,
                                     .target = target_col)
        } else if (methods %in% c(
          "run_mdt",
          "run_mlm",
          "run_udt",
          "run_ulm",
          "run_wmean",
          "run_wsum",
          "run_viper"
        )) {
          activities <-
            decoupleR_env[[methods]](
              expressions,
              net,
              .source = source_col,
              .target = target_col,
              .mor = mor_col
            )
        }
        activities <- activities %>%
          tidyr::pivot_wider(
            id_cols = 'source',
            names_from = 'condition',
            values_from = 'score'
          ) %>%
          tibble::column_to_rownames('source')
      }
    }
  } else{
    if (methods == "run_consensus") {
      activities <-
        decoupleR::decouple(expressions,
                 net,
                 .source = source_col,
                 .target = target_col)
    } else {
      activities <-
        decoupleR::decouple(
          expressions,
          net,
          .source = source_col,
          .target = target_col,
          statistics = methods
        )
    }
    # Transform to matrix
    activities <- activities %>%
      dplyr::filter(statistic == 'consensus') %>%
      decoupleR::pivot_wider_profile(id_cols = "source",
                          names_from = "condition",
                          values_from = "score")
  }

  slot(obj, assay)@assay_data <- activities
  slot(obj, assay)@assay_type = "Derived"

  slot(obj, assay)@log <-
    paste(obj@log, "\n\n", Sys.time(), ";\n\t", log, sep = "")
  return(obj)
})

#' updateGSAssay
#'
#' calculate geneset activity based on signature
#'
#' @param obj  BulkExperiment. BulkExperiment instance.
#' @param scale character. "row" means row-direct scale, "column" means column-directed scale, "none" means no scale.
#' @param genesets list. geneset list.
#' @param methods character. method used for calculation of geneset activity.
#' @param aggregate logic. if TRUE, consensus of geneset activity from all methods will be calculated.
#' @param log   character.any comment can be put in log.
#'
#' @return BulkExperiment instance
#' @export
#'

setGeneric("updateGSAssay", function(obj,
                                     scale = c("row", "column", "none"),
                                     genesets,
                                     methods = c("ssgsea", "gsva", "zscore"),
                                     aggregate = T,
                                     log = "update geneset score assay based on mRNA assay.")
  standardGeneric("updateGSAssay"))
setMethod("updateGSAssay", "BulkExperiment", function(obj,
                                                      scale = c("row", "column", "none"),
                                                      genesets,
                                                      methods = c("ssgsea", "gsva", "zscore"),
                                                      aggregate = T,
                                                      log = "update geneset score assay based on mRNA assay.") {
  obj@gs_assay <- obj@mRNA_assay
  obj@gs_assay@source_assay = obj@mRNA_assay
  if (obj@mRNA_assay@assay_type == "Derived") {
    expressions <- log2(obj@mRNA_assay@assay_data + 1)
  }
  if (obj@mRNA_assay@assay_type == "Processed") {
    expressions <- obj@mRNA_assay@assay_data
  }
  gs <-
    geneset_activity(
      expressions,
      scale = scale,
      genesets = marker_sets,
      methods = methods,
      aggregate = aggregate
    )
  if (aggregate) {
    gs_ <- gs[["agg_activity"]]
  } else {
    gs_ <- gs[[paste(methods, "activity", sep = "_")]]
  }

  obj@gs_assay@assay_data <- gs_
  obj@gs_assay@assay_type = "Derived"
  attr(obj, "gs") <- gs
  obj@log <- paste(obj@log, "\n\n", Sys.time(), ";\n\t", log, sep = "")
  return(obj)
})

#' updateContingeMetaActivessaytable
#'
#' update BulkExperiment contingence, Meta, activeassay tables.
#'
#' @param obj   BulkExperiment. BulkExperiment instance.
#' @param log   character.any comment can be put in log.
#'
#' @return BulkExperiment instance
#' @export
#'

setGeneric("updateContingeMetaActivessaytable", function(obj, log = "update experiment contingence table,meta table and active assay table.")
  standardGeneric("updateContingeMetaActivessaytable"))
setMethod("updateContingeMetaActivessaytable", "BulkExperiment", function(obj, log =
                                                                            "update experiment contingence table,meta table and active assay table.") {
  if (!is.empty.data.frame(obj@patient_info)) {
    consistent_patients <-
      intersect(obj@sample_info[["Patient_info"]], obj@patient_info[["Patient_info"]])
    only_sample_info_patients <-
      setdiff(obj@sample_info[["Patient_info"]], obj@patient_info[["Patient_info"]])
    only_patient_info_patients <-
      setdiff(obj@patient_info[["Patient_info"]], obj@sample_info[["Patient_info"]])
    if (length(only_sample_info_patients) != 0) {
      cat("Not all patients from sample_info are found in patient_info. Please check them!\n")
      cat(
        paste(only_sample_info_patients, collapse = ", "),
        " from sample_info are not found in patient_info.\n"
      )
    }
    if (length(only_patient_info_patients) != 0) {
      cat("Not all patients from patient_info are found in sample_info. Please check them!\n")
      cat(
        paste(only_patient_info_patients, collapse = ", "),
        " from patient_info are not found in sample_info.\n"
      )
    }
  }
  assays <-
    setdiff(slotNames(obj)[grepl("assay", slotNames(obj))], "activeassays_table")
  isactiveassay <-
    unname(sapply(assays, function(assay) {
      return(!(
        is.empty.data.frame(slot(obj, assay)@assay_info) &
          is.empty.data.frame(slot(obj, assay)@assay_data)
      ))
    }))
  activeassays <- assays[isactiveassay]
  cat(paste(
    "This experiment contains ",
    paste(activeassays, collapse = ","),
    "!\n",
    sep = ""
  ))
  assayclasses <-
    sapply(activeassays, function(assay) {
      class(slot(obj, assay))
    })
  cat(paste(
    "This experiment doesn't contains ",
    paste(setdiff(assays, activeassays), collapse = ","),
    "!\n",
    sep = ""
  ))

  if (sum(assayclasses == "RawAssay") != 0) {
    rawassays = activeassays[assayclasses == "RawAssay"]
    cat("This experiment contains RawAssay:",
        paste(rawassays, collapse = ", "),
        ".\n")
    all_rawassay_samples <-
      unique(as.vector(unname(unlist(
        sapply(rawassays, function(rawassay) {
          slot(obj, rawassay)@assay_info[["Sample_ID"]]
        })
      ))))
  }
  if (sum(assayclasses == "DerivedAssay") != 0) {
    derivedassays = activeassays[assayclasses == "DerivedAssay"]
    cat(
      "This experiment contains DerivedAssay:",
      paste(derivedassays, collapse = ", "),
      ".\n"
    )
    all_derivedassay_samples <-
      unique(as.vector(unname(unlist(
        sapply(derivedassays, function(derivedassay) {
          slot(obj, derivedassay)@assay_info[["Sample_ID"]]
        })
      ))))
  }

  if (all(all_derivedassay_samples %in% all_rawassay_samples)) {
    cat("all derivedassay samples come with consistent rawassay samples!\n")
  } else {
    cat("not all derivedassay samples come with consistent rawassay samples!\n")
    cat(
      "derivedassay samples: ",
      paste(
        setdiff(all_derivedassay_samples, all_rawassay_samples),
        collapse = ", "
      ),
      " are not foud in all rawassay samples!\n"
    )
    stop()
  }

  if (all(all_rawassay_samples %in% obj@sample_info[["Sample_ID"]])) {
    cat("all rawassay samples are found in  sample_info!\n")
  } else {
    cat("Not all rawassay samples are found in  sample_info!\n")
    cat(
      "rawassay samples: ",
      paste(
        setdiff(all_rawassay_samples, obj@sample_info[["Sample_ID"]]),
        collapse = ", "
      ),
      " are not foud in sample_info!\n"
    )
  }

  all_samples <-
    unique(c(all_rawassay_samples, obj@sample_info[["Sample_ID"]]))

  contingen_table <- data.frame(Sample_ID = all_samples)
  contingen_table <-
    merge(
      contingen_table,
      obj@sample_info,
      by = "Sample_ID",
      all.x = T,
      all.y = T
    )
  if (sum(assayclasses == "RawAssay") != 0) {
    for (rawassay in rawassays) {
      contingen_table[[rawassay]] = ifelse(contingen_table[["Sample_ID"]] %in% slot(obj, rawassay)@assay_info[["Sample_ID"]],
                                           TRUE,
                                           FALSE)
    }
  }
  if (sum(assayclasses == "DerivedAssay") != 0) {
    for (derivedassay in derivedassays) {
      contingen_table[[derivedassay]] = ifelse(contingen_table[["Sample_ID"]] %in% slot(obj, derivedassay)@assay_info[["Sample_ID"]],
                                               TRUE,
                                               FALSE)
    }
  }

  meta_table = merge(obj@patient_info,
                     contingen_table,
                     by = "Patient_ID",
                     all.y = T)
  meta_table = meta_table[match(contingen_table[["Sample_ID"]], meta_table[["Sample_ID"]]), ]
  meta_table = meta_table[, c("Sample_ID", "Patient_ID", setdiff(colnames(meta_table), c("Sample_ID", 'Patient_ID')))]
  meta_table <- meta_table[!duplicated(meta_table), ]

  obj@contingen_table <- contingen_table
  obj@meta_table <- meta_table
  activeassays_table <-
    do.call(rbind, lapply(activeassays, function(activeassay) {
      activeassays_table = obj@meta_table[, -match(activeassays, colnames(obj@meta_table))][obj@meta_table[[activeassay]], ]
      activeassays_table[["active_assay"]] = activeassay
      return(activeassays_table)
    }))
  activeassays_table <-
    as.data.frame(
      tidyr::pivot_wider(
        activeassays_table,
        id_cols = obj@columns_for_biofunctional_id,
        names_from = "active_assay",
        values_from = "Sample_ID",
        values_fill = NA,
        values_fn = function(values) {
          if (length(values) > 1) {
            cat("repeat samples!\n")
          }
          paste(values, collapse = ";")
        }
      )
    )
  obj@activeassays_table <- activeassays_table
  obj@log <- paste(obj@log, "\n\n", Sys.time(), ";\n\t", log, sep = "")
  return(obj)
})


#' updateLog
#'
#' update BulkExperiment log. collect all assay logs, and merged into BulkExperiment log.
#'
#' @param obj BulkExperiment. BulkExperiment instance.
#'
#' @return BulkExperiment instance.
#' @export
#'

setGeneric("updateLog", function(obj)
  standardGeneric("updateLog"))
setMethod("updateLog", "BulkExperiment", function(obj) {
  assays <-
    setdiff(slotNames(obj)[grepl("assay", slotNames(obj))], "activeassays_table")
  isactiveassay <-
    unname(sapply(assays, function(assay) {
      return(!(
        is.empty.data.frame(slot(obj, assay)@assay_info) &
          is.empty.data.frame(slot(obj, assay)@assay_data)
      ))
    }))
  activeassays <- assays[isactiveassay]
  assayclasses <-
    sapply(activeassays, function(assay) {
      class(slot(obj, assay))
    })

  if (sum(assayclasses == "DerivedAssay") != 0) {
    derivedassays = activeassays[assayclasses == "DerivedAssay"]
    for (derivedassay in derivedassays) {
      obj@log <- paste(slot(obj, derivedassay)@log, obj@log, sep = "\n\n")
    }
  }

  if (sum(assayclasses == "RawAssay") != 0) {
    rawassays = activeassays[assayclasses == "RawAssay"]
    for (rawassay in rawassays) {
      obj@log <- paste(slot(obj, rawassay)@log, obj@log, sep = "\n\n")
    }

  }

  return(obj)
})


#' subsetExperiment
#'
#' according to the query, subset BulkExperiment. two way to do it:
#' directly provide subset samples to param keep_samples
#' using query.
#'
#' @param obj BulkExperiment. BulkExperiment instance.
#' @param project character. subset project name, used for output directory.
#' @param with_patient_info logic. whether with patient information.
#' @param with_sample_info logic. whether with sample information.
#' @param with_DNA_sequencing_assay logic. whether withDNA sequencing assay.
#' @param with_RNA_sequencing_assay logic. whether with RNA sequencing assay.
#' @param with_methylation_assay logic. whether with methylation assay.
#' @param with_protein_assay logic. whether with protein assay.
#' @param with_mdl_assay logic. whether with mdl assay.
#' @param with_mIF_assay logic. whether with mIF assay.
#' @param with_purity_assay logic. whether with purith assay.
#' @param with_snp_assay logic. whether with snp assay.
#' @param with_indel_assay logic. whether with indel assay.
#' @param with_snp_indel_assay logic. whether with mutation assay.
#' @param with_clone_assay logic. whether with canopy clone assay.
#' @param with_cnv_assay logic. whether with copy number assay.
#' @param with_mRNA_assay logic. whether with mRNA expression assay.
#' @param with_miRNA_assay logic. whether with miRNA assay.
#' @param with_lncRNA_assay logic. whether with lncRNA assay.
#' @param with_icf_assay logic. whether with immune cellular fraction assay.
#' @param with_activity_assay logic. whether with protein activity assay.
#' @param with_pathway_activity_assay logic. whether with pathway activity assay.
#' @param with_tf_activity_assay logic. whether with transcription factor activity assay.
#' @param with_lr_activity_assay logic. whether with ligand/receptor activity assay.
#' @param with_gs_assay logic. whether with geneset activity assay.
#' @param with_fusion_assay logic. whether with fusion assay.
#' @param query character. subsetting query.
#' @param selected_assays character. assays to be kept.
#' @param keep_patients character. patients to be kept.
#' @param keep_samples character. samples to be kept.
#' @param compact logic.compact(sample containing all active assays) forms of BulkExperiment
#' @param log   character.any comment can be put in log.
#'
#' @return BulkExperiment instance
#' @export
#'

setGeneric("subsetExperiment", function(obj,
                                        project = "subproject",
                                        with_patient_info = FALSE,
                                        with_sample_info = FALSE,
                                        with_DNA_sequencing_assay = FALSE,
                                        with_RNA_sequencing_assay = FALSE,
                                        with_methylation_assay = FALSE,
                                        with_protein_assay = FALSE,
                                        with_mdl_assay = FALSE,
                                        with_mIF_assay = FALSE,
                                        with_purity_assay = FALSE,
                                        with_snp_assay = FALSE,
                                        with_indel_assay = FALSE,
                                        with_snp_indel_assay = FALSE,
                                        with_clone_assay = FALSE,
                                        with_cnv_assay = FALSE,
                                        with_mRNA_assay = FALSE,
                                        with_miRNA_assay = FALSE,
                                        with_lncRNA_assay = FALSE,
                                        with_icf_assay = FALSE,
                                        with_activity_assay = FALSE,
                                        with_pathway_activity_assay = FALSE,
                                        with_tf_activity_assay = FALSE,
                                        with_lr_activity_assay = FALSE,
                                        with_gs_assay = FALSE,
                                        with_fusion_assay = FALSE,
                                        query = "",
                                        selected_assays = NULL,
                                        keep_patients,
                                        keep_samples,
                                        compact = F,
                                        log = "subset experiment according to defined filter and queries.")
           standardGeneric("subsetExperiment"))
setMethod("subsetExperiment", "BulkExperiment", function(obj,
                                                         project = "subproject",
                                                         with_patient_info = FALSE,
                                                         with_sample_info = FALSE,
                                                         with_DNA_sequencing_assay =
                                                           FALSE,
                                                         with_RNA_sequencing_assay =
                                                           FALSE,
                                                         with_methylation_assay =
                                                           FALSE,
                                                         with_protein_assay =
                                                           FALSE,
                                                         with_mdl_assay = FALSE,
                                                         with_mIF_assay = FALSE,
                                                         with_purity_assay = FALSE,
                                                         with_snp_assay = FALSE,
                                                         with_indel_assay = FALSE,
                                                         with_snp_indel_assay =
                                                           FALSE,
                                                         with_clone_assay = FALSE,
                                                         with_cnv_assay = FALSE,
                                                         with_mRNA_assay = FALSE,
                                                         with_miRNA_assay = FALSE,
                                                         with_lncRNA_assay = FALSE,
                                                         with_icf_assay = FALSE,
                                                         with_activity_assay =
                                                           FALSE,
                                                         with_pathway_activity_assay =
                                                           FALSE,
                                                         with_tf_activity_assay =
                                                           FALSE,
                                                         with_lr_activity_assay =
                                                           FALSE,
                                                         with_gs_assay = FALSE,
                                                         with_fusion_assay = FALSE,
                                                         query = "",
                                                         selected_assays = NULL,
                                                         keep_patients,
                                                         keep_samples,
                                                         compact = F,
                                                         log = "subset experiment according to defined filter and queries.") {
  if (is.empty.data.frame(obj@meta_table)) {
    obj <- updateContingeMetaActivessaytable(obj)
  }
  active_assays <-
    colnames(obj@meta_table)[grepl("assay", colnames(obj@meta_table))]
  active_assay_table <-
    do.call(rbind, lapply(active_assays, function(active_assay) {
      active_meta_table = obj@meta_table[, -match(active_assays, colnames(obj@meta_table))][obj@meta_table[[active_assay]], ]
      active_meta_table[["active_assay"]] = active_assay
      return(active_meta_table)
    }))
  if (with_patient_info) {
    active_assay_table <-
      active_assay_table[active_assay_table$Patient_ID %in% obj@patient_info[["Patient_ID"]], ]
  }
  if (with_sample_info) {
    active_assay_table <-
      active_assay_table[active_assay_table$Sample_ID %in% obj@sample_info[["Sample_ID"]], ]
  }

  query_active_assays <-
    setdiff(slotNames(obj)[grepl("assay", slotNames(obj))], "activeassays_table")[c(
      with_DNA_sequencing_assay,
      with_RNA_sequencing_assay,
      with_methylation_assay,
      with_protein_assay,
      with_mdl_assay,
      with_mIF_assay,
      with_purity_assay,
      with_snp_assay,
      with_indel_assay,
      with_snp_indel_assay,
      with_clone_assay,
      with_cnv_assay,
      with_mRNA_assay,
      with_miRNA_assay,
      with_lncRNA_assay,
      with_icf_assay,
      with_activity_assay,
      with_pathway_activity_assay,
      with_tf_activity_assay,
      with_lr_activity_assay,
      with_gs_assay,
      with_fusion_assay
    )]

  for (query_active_assay in query_active_assays) {
    if (is.empty.data.frame(slot(obj, query_active_assay)@assay_info)) {
      stop(
        paste(
          query_active_assay,
          " was an empty assay (not active assay),Please check it.",
          sep = ""
        )
      )
    }
  }

  info_db <- RSQLite::dbConnect(RSQLite::SQLite(), "")
  RSQLite::dbWriteTable(info_db, "meta_table", active_assay_table)
  if(query != ""){
    pre_query <- "SELECT * from meta_table where"
    query_results <-
      RSQLite::dbGetQuery(info_db, paste(pre_query, query, sep = " "))
  } else {
    pre_query <- "SELECT * from meta_table"
    query_results <-
      RSQLite::dbGetQuery(info_db, pre_query)
  }
  query_results <- query_results[, obj@columns_for_biofunctional_id]
  query_results <-
    query_results[!duplicated(query_results), obj@columns_for_biofunctional_id]
  query_results <-
    merge(query_results,
          active_assay_table,
          obj@columns_for_biofunctional_id)
  RSQLite::dbDisconnect(info_db)


  sub_query_active_assay_table <-
    as.data.frame(
      tidyr::pivot_wider(
        query_results,
        id_cols = obj@columns_for_biofunctional_id,
        names_from = "active_assay",
        values_from = "Sample_ID",
        values_fill = NA,
        values_fn = function(values) {
          if (length(values) > 1) {
            cat("repeat samples!")
          }
          paste(values, collapse = ";")
        },
      )
    )


  sub_obj <- obj
  if (is.null(selected_assays)) {
    selected_assays <- active_assays
  }

  if (compact) {
    sub_obj@compact = compact
    selected_sub_active_assay_table <-
      sub_query_active_assay_table[c(F, T)[rowProds(!is.na(sub_query_active_assay_table[, selected_assays, drop =
                                                                                          F])) + 1], ]
    sub_obj@patient_info <-
      sub_obj@patient_info[sub_obj@patient_info$Patient_ID %in%
        unique(selected_sub_active_assay_table$Patient_ID), ]
    sub_obj@patient_info <-
      sub_obj@patient_info[!duplicated(sub_obj@patient_info), ]
    if (missing(keep_samples)) {
      keep_samples <-
        na.omit(as.character(as.character(
          as.matrix(selected_sub_active_assay_table[, selected_assays])
        )))
      keep_samples <-
        unique(unlist(lapply(keep_samples, function(keep_sample) {
          unlist(strsplit(keep_samples, ";"))
        })))
    }
    sub_obj@sample_info <-
      sub_obj@sample_info[sub_obj@sample_info$Sample_ID %in% keep_samples, ]
    sub_obj@sample_info <-
      sub_obj@sample_info[!duplicated(sub_obj@sample_info), ]
    if(missing(keep_patients)){
      sub_obj@patient_info<-sub_obj@patient_info[sub_obj@patient_info$Patient_ID %in% sub_obj@sample_info$Patient_ID,]
    } else{
      sub_obj@patient_info<-obj@patient_info[obj@patient_info$Patient_ID %in% keep_patients,]
    }

    for (selected_assay in selected_assays) {
      slot(sub_obj, selected_assay) <-
        subsetAssay(
          slot(sub_obj, selected_assay),
          subsamples = na.omit(selected_sub_active_assay_table[[selected_assay]])
        )
    }
  } else {
    sub_obj@patient_info <-
      sub_obj@patient_info[sub_obj@patient_info$Patient_ID %in% sub_query_active_assay_table$Patient_ID, ]
    sub_obj@patient_info <-
      sub_obj@patient_info[!duplicated(sub_obj@patient_info), ]
    if (missing(keep_samples)) {
      keep_samples <-
        na.omit(as.character(as.matrix(sub_query_active_assay_table[, selected_assays])))
      keep_samples <-
        unique(unlist(lapply(keep_samples, function(keep_sample) {
          unlist(strsplit(keep_samples, ";"))
        })))
    }
    sub_obj@sample_info <-
      sub_obj@sample_info[sub_obj@sample_info$Sample_ID %in% keep_samples, ,drop=F]
    sub_obj@sample_info <-
      sub_obj@sample_info[!duplicated(sub_obj@sample_info), ]
    if(missing(keep_patients)){
      sub_obj@patient_info<-sub_obj@patient_info[sub_obj@patient_info$Patient_ID %in% sub_obj@sample_info$Patient_ID,]
    } else{
      sub_obj@patient_info<-obj@patient_info[obj@patient_info$Patient_ID %in% keep_patients,]
    }

    for (selected_assay in selected_assays) {

      print(selected_assay)
      slot(sub_obj, selected_assay) <-
        subsetAssay(slot(sub_obj, selected_assay),
                    subsamples = na.omit(keep_samples))
    }
  }
  sub_obj@project = project
  sub_obj@log <-
    paste(sub_obj@log, "\n\n", Sys.time(), ";\n\t", log, sep = "")
  sub_obj <- updateContingeMetaActivessaytable(sub_obj)
  return(sub_obj)
})

#' saveExperiment
#'
#' save structure of BulkExperiment
#'
#' @param obj BulkExperiment. BulkExperiment instance.
#' @param output_dir character. output directory, if missing, use project/experiment_name as output directory.
#' @param save_patient_info logic. whether to save patient information.
#' @param save_sample_info logic. whether to save sample information.
#' @param save_assays logic. whether to save assays.
#' @param save_assay_info logic. whether to save assay information.
#' @param save_assay_data logic. whether to save assay data.
#' @param save_log logic. whether to BulkExperiment log.
#' @param log   character.any comment can be put in log.
#'
#' @return no return
#' @export
#'

setGeneric("saveExperiment", function(obj,
                                      output_dir,
                                      save_patient_info = T,
                                      save_sample_info = T,
                                      save_assays = T,
                                      save_assay_info = T,
                                      save_assay_data = T,
                                      save_log = T,
                                      log = "save experiment structure, including patient info, sample info and active assays if exists.")
  standardGeneric("saveExperiment"))
setMethod("saveExperiment", "BulkExperiment", function(obj,
                                                       output_dir,
                                                       save_patient_info = T,
                                                       save_sample_info = T,
                                                       save_assays = T,
                                                       save_assay_info = T,
                                                       save_assay_data = T,
                                                       save_log = T,
                                                       log = "save experiment structure, including patient info, sample info and active assays if exists.") {
  if (missing(output_dir)) {
    output_dir <- file.path(obj@project, obj@experiment_name)
    if (!dir.exists(output_dir)) {
      dir.create(output_dir, recursive = T)
    }
  }
  if (save_patient_info) {
    if (!is.empty.data.frame(obj@patient_info)) {
      write.csv(
        obj@patient_info,
        file.path(output_dir, "patient_info.csv"),
        row.names = F,
        quote = F
      )
    }
  }
  if (save_sample_info) {
    if (!is.empty.data.frame(obj@sample_info)) {
      write.csv(
        obj@sample_info,
        file.path(output_dir, "sample_info.csv"),
        row.names = F,
        quote = F
      )
    }
  }

  if (is.empty.data.frame(obj@activeassays_table)) {
    obj <- updateContingeMetaActivessaytable(obj)
  }

  active_assays <-
    colnames(obj@activeassays_table)[grepl("assay", colnames(obj@activeassays_table))]

  if (save_assays) {
    for (active_assay in active_assays) {
      assay <- slot(obj, active_assay)
      output_dir_ <- file.path(output_dir, assay@assay_name)
      if (!dir.exists(output_dir_)) {
        dir.create(output_dir_, recursive = T)
      }
      saveAssay(
        assay,
        output_dir = output_dir_,
        save_assay_info = save_assay_info,
        save_assay_data = save_assay_data,
        save_log = save_log
      )
    }
  }
  obj <- updateLog(obj)
  obj@log = paste(obj@log, "\n\n", Sys.time(), ";\n\t", log, sep = "")
  if (save_log) {
    cat(obj@log, file = file.path(output_dir, "log.txt"))
  }
})

# ── EcoTyper assay update ─────────────────────────────────────────────────────

#' Run EcoTyper recovery and update ecotyper_assay slot
#'
#' Scores the mRNA_assay against an EcoTyper reference entirely within R (no
#' external Rscript call) and stores ecotype and cell-state abundances in the
#' ecotyper_assay slot as a wide DerivedAssay.
#'
#' \strong{Mixed-cohort datasets:} EcoTyper references are tumour-type-specific.
#' Use \code{tumor_category_col} to name a column in \code{patient_info} (or
#' \code{sample_info}) that classifies each patient as \code{"Carcinoma"},
#' \code{"Lymphoma"}, \code{"Sarcoma"} (planned), or \code{"Other"}.  When
#' provided, the function automatically subsets mRNA_assay to samples matching
#' \code{cancer_type} before scoring.
#'
#' @param obj BulkExperiment instance
#' @param ecotyper_dir character; path to cloned EcoTyper repository (reference
#'   data are read from its EcoTyper/<cancer_type>/<cancer_type>_Fractions/ tree)
#' @param cancer_type character; reference to use: \code{"Carcinoma"} (default,
#'   CE1–CE10), \code{"Lymphoma"} (LE1–LE9), or \code{"SoftTissueSarcoma"}
#'   (E1–E3).
#' @param tumor_category_col character or NULL; name of a column in
#'   \code{patient_info} (preferred) or \code{sample_info} holding tumour
#'   category labels (\code{"Carcinoma"}, \code{"Lymphoma"},
#'   \code{"SoftTissueSarcoma"}, or \code{"Other"}).  When non-NULL, only
#'   samples labelled \code{cancer_type} are scored.
#' @param measurement character; \code{"TPM"}/\code{"FPKM"} for raw linear-scale
#'   data (auto-detect: \code{log2(x+1)} if max > 50 AND all values >= 0; a
#'   warning is issued if any values are negative); \code{"log2"} for
#'   already-log2 or batch-corrected data (auto-detect skipped, z-score
#'   directly).  Use \code{"log2"} for output of \code{updateProcessedmRNA()}.
#' @param biol_level character; features to store: "ecotype" (ECO_* rows),
#'   "cell_state" (CS_* rows), "ce_cellstate" (ECOCS_* CE-level cell-state mean
#'   sums), or "both" (all three)
#' @param n_iter integer; NMF H-update iterations (default 2000)
#' @param seed integer or NULL; RNG seed for H initialisation; NULL (default)
#'   gives non-deterministic results matching original EcoTyper behaviour
#' @param log character; description appended to experiment log
#' @return BulkExperiment instance with ecotyper_assay slot populated
#' @export
setGeneric("updateEcotyperAssay",
  function(obj, ecotyper_dir,
           cancer_type        = "Carcinoma",
           tumor_category_col = NULL,
           measurement        = c("TPM", "FPKM", "log2"),
           biol_level         = c("ecotype", "cell_state", "ce_cellstate", "both"),
           n_iter             = 2000L,
           seed               = NULL,
           log = "run EcoTyper recovery and update ecotyper_assay.")
  standardGeneric("updateEcotyperAssay"))

setMethod("updateEcotyperAssay", "BulkExperiment", function(
    obj, ecotyper_dir,
    cancer_type        = "Carcinoma",
    tumor_category_col = NULL,
    measurement        = c("TPM", "FPKM", "log2"),
    biol_level         = c("ecotype", "cell_state", "ce_cellstate", "both"),
    n_iter             = 2000L,
    seed               = NULL,
    log = "run EcoTyper recovery and update ecotyper_assay.") {

  measurement <- match.arg(measurement)
  biol_level  <- match.arg(biol_level)

  # ── Subset to matching tumour category if requested ─────────────────────────
  scoring_assay <- obj@mRNA_assay
  if (!is.null(tumor_category_col)) {
    if (tumor_category_col %in% names(obj@patient_info)) {
      if (!"Patient_ID" %in% names(obj@patient_info))
        stop("patient_info must have a Patient_ID column to use tumor_category_col")
      if (!"Patient_ID" %in% names(obj@sample_info))
        stop("sample_info must have a Patient_ID column to use tumor_category_col via patient_info")
      keep_pts  <- obj@patient_info$Patient_ID[
        obj@patient_info[[tumor_category_col]] == cancer_type]
      keep_sids <- obj@sample_info$Sample_ID[
        obj@sample_info$Patient_ID %in% keep_pts]
    } else if (tumor_category_col %in% names(obj@sample_info)) {
      keep_sids <- obj@sample_info$Sample_ID[
        obj@sample_info[[tumor_category_col]] == cancer_type]
    } else {
      stop("Column '", tumor_category_col,
           "' not found in patient_info or sample_info.\n",
           "Add a column with values: Carcinoma / Lymphoma / SoftTissueSarcoma / Other")
    }
    keep_sids <- intersect(keep_sids, colnames(obj@mRNA_assay@assay_data))
    if (length(keep_sids) == 0)
      stop("No mRNA_assay samples have ", tumor_category_col, " == '",
           cancer_type, "'. Check the column values.")
    message("EcoTyper (", cancer_type, "): scoring ", length(keep_sids),
            " of ", ncol(obj@mRNA_assay@assay_data), " samples")
    scoring_assay@assay_data <- obj@mRNA_assay@assay_data[, keep_sids, drop = FALSE]
  }

  # ── Score inline ─────────────────────────────────────────────────────────────
  ecotyper_data <- utiltools::run_ecotyper_recovery_inline(
    scoring_assay,
    ecotyper_dir = ecotyper_dir,
    cancer_type  = cancer_type,
    measurement  = measurement,
    n_iter       = n_iter,
    seed         = seed)

  prepared <- utiltools::prepare_ecotyper_features(
    ecotyper_data   = ecotyper_data,
    sample_metadata = obj@sample_info,
    sample_id_col   = "Sample_ID",
    biol_level      = biol_level)

  if (is.null(prepared$baseline) || nrow(prepared$baseline) == 0)
    stop("EcoTyper returned no abundance data matching sample_info$Sample_ID")

  eco_mat <- prepared$baseline
  rownames(eco_mat) <- eco_mat[["Sample_ID"]]
  eco_mat <- eco_mat[, prepared$feature_ids, drop = FALSE]
  eco_mat <- t(eco_mat)   # features as rows, samples as columns (wide format)

  eco_assay             <- new("DerivedAssay")
  eco_assay@assay_type  <- "Derived"
  eco_assay@data_format <- "w"
  eco_assay@assay_data  <- as.data.frame(eco_mat)
  eco_assay@source_assay <- obj@mRNA_assay

  obj@ecotyper_assay <- AlignAssay(eco_assay, obj@sample_info)
  obj@log <- paste(obj@log, "\n\n", Sys.time(), ";\n\t", log, sep = "")
  return(obj)
})


#' updateAllelicCNAssay
#'
#' Store allele-specific copy-number segments from Sequenza into the
#' \code{allelic_cnv_assay} slot.  The input is the \code{$segments} element
#' returned by \code{readSequenzaDir()}.
#'
#' @param obj BulkExperiment. A BulkExperiment instance.
#' @param allelic_cn_data data.frame. Allele-specific segments as returned by
#'   \code{readSequenzaDir()$segments}.  Required columns:
#'   \code{Sample_ID, chromosome, start, end, segmean, CNt, A, B}.
#' @param log character. Comment appended to the experiment log.
#'
#' @details
#' Data are stored in long format (\code{data_format = "l"}) with
#' \code{sample_id_column = "Sample_ID"}.  The \code{segmean} column
#' (\code{= log2(depth.ratio)}) preserves compatibility with
#' \code{updateProcessedCNV()} / \code{isar_transform()} / \code{gggenome()}.
#' \code{A} and \code{B} are the major and minor allele copy numbers used by
#' \code{updateSampleCNMetrics()} and \code{updateArmCNAssay()}.
#'
#' @return BulkExperiment instance with populated \code{allelic_cnv_assay} slot.
#' @export
#'

setGeneric("updateAllelicCNAssay",
           function(obj, allelic_cn_data,
                    log = "store Sequenza allele-specific CN segments in allelic_cnv_assay")
             standardGeneric("updateAllelicCNAssay"))
setMethod("updateAllelicCNAssay", "BulkExperiment",
          function(obj, allelic_cn_data,
                   log = "store Sequenza allele-specific CN segments in allelic_cnv_assay") {
  required_cols <- c("Sample_ID", "chromosome", "start", "end", "segmean", "CNt", "A", "B")
  stopifnot("allelic_cn_data is missing required columns (Sample_ID, chromosome, start, end, segmean, CNt, A, B)" =
              all(required_cols %in% colnames(allelic_cn_data)))
  assay_               <- new("DerivedAssay")
  assay_@assay_type    <- "Derived"
  assay_@data_format   <- "l"
  assay_@sample_id_column <- "Sample_ID"
  assay_@assay_data    <- allelic_cn_data
  obj@allelic_cnv_assay <- assay_
  obj@log <- paste(obj@log, "\n\n", Sys.time(), ";\n\t", log, sep = "")
  return(obj)
})


#' updateSampleCNMetrics
#'
#' Compute per-sample copy-number summary metrics and merge them into
#' \code{sample_info}.  Metrics are derived from two sources:
#' FGA and CIN from the non-allelic \code{cnv_assay} (GISTIC2/exomeCN);
#' LOH fraction, WGD, and scarHRD scores from the allele-specific
#' \code{allelic_cnv_assay} (Sequenza).
#'
#' @param obj BulkExperiment. A BulkExperiment instance.  \code{cnv_assay}
#'   and \code{purity_assay} must be populated before calling this method.
#'   \code{allelic_cnv_assay} is optional; allele-specific metrics are
#'   \code{NA} if it is absent.
#' @param purity_threshold numeric. Samples with \code{cellularity} below this
#'   threshold receive \code{low_purity = TRUE} and \code{NA} for all CN
#'   metrics.  Recommended tiers: 0.20 for TMB/SNV analyses, 0.30 for
#'   allele-specific CN/HRD/WGD, 0.40 for CCF/clonality.  Default 0.30.
#' @param genome character. Reference genome: \code{"hg19"} or \code{"hg38"}.
#'   Passed to \code{compute_cn_metrics()} for scarHRD reference selection.
#' @param fga_threshold numeric. Log2 deviation threshold for FGA.
#'   Segments with \code{|segmean| > fga_threshold} count as altered.
#'   Default 0.2 (Mermel et al. 2011 \emph{Genome Biol}).
#' @param log character. Comment appended to the experiment log.
#'
#' @details
#' New columns added to \code{sample_info}:
#' \describe{
#'   \item{\code{FGA}}{Fraction of autosomal genome with |segmean| > fga_threshold.
#'     From \code{cnv_assay}. Ref: Mermel et al. 2011.}
#'   \item{\code{CIN}}{Autosomal segment count (proxy for CN breakpoint burden).
#'     From \code{cnv_assay}. Ref: Taylor et al. 2018 \emph{Cancer Cell}.}
#'   \item{\code{LOH_fraction}}{Fraction of autosomal genome with minor allele B = 0.
#'     From \code{allelic_cnv_assay}. Ref: Favero et al. 2015 \emph{Ann Oncol}.}
#'   \item{\code{WGD}}{Logical. \code{TRUE} if segment-length-weighted median of major
#'     allele A >= 1.5 or ploidy > 2.7. From \code{allelic_cnv_assay}.
#'     Ref: Bielski et al. 2018 \emph{Nat Genet}.}
#'   \item{\code{scarHRD_score}}{Composite HRD score (LST + TNAI + NLOH).
#'     From \code{allelic_cnv_assay}. Ref: Sztupinszki et al. 2018 \emph{NPJ Breast Cancer}.}
#'   \item{\code{scarHRD_LST}}{Large-scale state transitions.}
#'   \item{\code{scarHRD_TNAI}}{Telomeric allelic imbalance.}
#'   \item{\code{scarHRD_NLOH}}{Number of LOH regions >= 15 Mb.}
#'   \item{\code{low_purity}}{Logical. \code{TRUE} if cellularity < purity_threshold.
#'     CN metrics set to NA for these samples.}
#'   \item{\code{purity_ambiguous}}{Logical. Copied from \code{purity_assay@assay_data}
#'     if that column exists (populated by \code{readSequenzaDir()}).}
#' }
#'
#' @return BulkExperiment instance with updated \code{sample_info}.
#' @export
#'

setGeneric("updateSampleCNMetrics",
           function(obj,
                    purity_threshold = 0.3,
                    genome           = c("hg19", "hg38"),
                    fga_threshold    = 0.2,
                    log = "update sample_info with CN metrics: FGA, CIN, LOH, WGD, scarHRD")
             standardGeneric("updateSampleCNMetrics"))
setMethod("updateSampleCNMetrics", "BulkExperiment",
          function(obj,
                   purity_threshold = 0.3,
                   genome           = c("hg19", "hg38"),
                   fga_threshold    = 0.2,
                   log = "update sample_info with CN metrics: FGA, CIN, LOH, WGD, scarHRD") {
  genome <- match.arg(genome)
  stopifnot("cnv_assay is empty — run readCN() and load data first" =
              !is.empty.data.frame(obj@cnv_assay@assay_data))
  stopifnot("purity_assay is empty — run readPurity() / readSequenzaDir() first" =
              !is.empty.data.frame(obj@purity_assay@assay_data))

  purities      <- obj@purity_assay@assay_data
  nonallelic    <- obj@cnv_assay@assay_data
  has_allelic   <- !is.empty.data.frame(obj@allelic_cnv_assay@assay_data)
  allelic_all   <- if (has_allelic) obj@allelic_cnv_assay@assay_data else NULL
  has_purity_ambiguous <- "purity_ambiguous" %in% colnames(purities)

  # Initialise new columns in sample_info
  new_cols <- c("FGA", "CIN", "LOH_fraction", "WGD",
                "scarHRD_score", "scarHRD_LST", "scarHRD_TNAI", "scarHRD_NLOH",
                "low_purity", "purity_ambiguous")
  for (col in new_cols) {
    if (!col %in% colnames(obj@sample_info)) {
      obj@sample_info[[col]] <- NA
    }
  }

  samples <- obj@sample_info[["Sample_ID"]]
  for (samp in samples) {
    idx <- match(samp, obj@sample_info[["Sample_ID"]])
    purity_idx <- match(samp, purities[["Sample_ID"]])
    if (is.na(purity_idx)) next

    cellularity <- purities[purity_idx, "cellularity"]
    ploidy_val  <- purities[purity_idx, "ploidy"]

    # Propagate purity_ambiguous flag if available
    if (has_purity_ambiguous) {
      obj@sample_info[idx, "purity_ambiguous"] <- purities[purity_idx, "purity_ambiguous"]
    }

    # Below purity threshold: flag and skip metric computation
    if (!is.na(cellularity) && cellularity < purity_threshold) {
      obj@sample_info[idx, "low_purity"] <- TRUE
      next
    }
    obj@sample_info[idx, "low_purity"] <- FALSE

    # Non-allelic segments for this sample
    samp_id_col <- obj@cnv_assay@sample_id_column
    if (samp_id_col == "") samp_id_col <- "Sample_ID"
    non_segs <- nonallelic[nonallelic[[samp_id_col]] == samp, ]

    # Allelic segments for this sample (NULL if not loaded)
    allelic_segs <- NULL
    if (has_allelic) {
      allelic_segs <- allelic_all[allelic_all[["Sample_ID"]] == samp, ]
      if (nrow(allelic_segs) == 0) allelic_segs <- NULL
    }

    m <- utiltools::compute_cn_metrics(
      nonallelic_segments = non_segs,
      allelic_segments    = allelic_segs,
      purity              = cellularity,
      ploidy              = ploidy_val,
      genome              = genome,
      fga_threshold       = fga_threshold
    )

    obj@sample_info[idx, "FGA"]          <- m$FGA
    obj@sample_info[idx, "CIN"]          <- m$CIN
    obj@sample_info[idx, "LOH_fraction"] <- m$LOH_fraction
    obj@sample_info[idx, "WGD"]          <- m$WGD
    obj@sample_info[idx, "scarHRD_score"]<- m$scarHRD_score
    obj@sample_info[idx, "scarHRD_LST"]  <- m$scarHRD_LST
    obj@sample_info[idx, "scarHRD_TNAI"] <- m$scarHRD_TNAI
    obj@sample_info[idx, "scarHRD_NLOH"] <- m$scarHRD_NLOH
  }

  obj@log <- paste(obj@log, "\n\n", Sys.time(), ";\n\t", log, sep = "")
  return(obj)
})


#' updateArmCNAssay
#'
#' Compute a per-sample arm-level copy-number matrix and store it in the
#' \code{arm_cn_assay} slot.  Produces the same format as GISTIC2's
#' \code{broad_values_by_arm.txt} (arms x samples, weighted-mean CNt values)
#' enabling direct use with \code{runAssayDifAnalysis()},
#' \code{runAssayunSupervisedAnalysis()}, \code{runAssaySurvivalSignatureAnalysis()},
#' and \code{ggarms()}.
#'
#' @param obj BulkExperiment. A BulkExperiment instance.  Either
#'   \code{allelic_cnv_assay} or \code{cnv_assay} must be populated.
#' @param use_allelic logical. If \code{TRUE} (default) and
#'   \code{allelic_cnv_assay} is populated, use it (provides \code{CNt} per
#'   segment); otherwise fall back to \code{cnv_assay} (uses \code{CNt} if
#'   present, else derives approximate CNt from \code{segmean} using ploidy).
#' @param genome character. Reference genome: \code{"hg19"} or \code{"hg38"}.
#'   Selects arm boundaries from \code{GenVisR::cytoGeno}.
#' @param log character. Comment appended to the experiment log.
#'
#' @details
#' Arm boundaries are derived from \code{GenVisR::cytoGeno} — the same source
#' used by \code{ggarms()}.  For each arm, a segment-length-weighted mean
#' \code{CNt} is computed over overlapping segments (clipped to arm boundaries).
#' The resulting matrix (arms as rows, Sample_IDs as columns) is stored in
#' \code{arm_cn_assay@assay_data} in wide format (\code{data_format = "w"}).
#'
#' \strong{Downstream analyses:}
#' \itemize{
#'   \item \code{runAssayDifAnalysis(assay_name = "arm_cn_assay")} — differential arm CN
#'   \item \code{runAssayunSupervisedAnalysis(assay_name = "arm_cn_assay")} — clustering
#'   \item \code{runAssaySurvivalSignatureAnalysis(assay_name = "arm_cn_assay")} — LASSO-Cox
#'   \item \code{ggarms()} — visualization (supply arm_cn_assay data as the \code{arms} argument)
#' }
#'
#' @return BulkExperiment instance with populated \code{arm_cn_assay} slot.
#' @export
#'

setGeneric("updateArmCNAssay",
           function(obj,
                    use_allelic = TRUE,
                    genome      = c("hg19", "hg38"),
                    log = "compute arm-level CN matrix and store in arm_cn_assay")
             standardGeneric("updateArmCNAssay"))
setMethod("updateArmCNAssay", "BulkExperiment",
          function(obj,
                   use_allelic = TRUE,
                   genome      = c("hg19", "hg38"),
                   log = "compute arm-level CN matrix and store in arm_cn_assay") {
  genome <- match.arg(genome)

  has_allelic    <- !is.empty.data.frame(obj@allelic_cnv_assay@assay_data)
  has_nonallelic <- !is.empty.data.frame(obj@cnv_assay@assay_data)
  stopifnot("Both cnv_assay and allelic_cnv_assay are empty — populate at least one first" =
              has_allelic || has_nonallelic)
  stopifnot("purity_assay is empty — ploidy is needed for arm classification" =
              !is.empty.data.frame(obj@purity_assay@assay_data))

  use_allelic_data <- use_allelic && has_allelic
  seg_all  <- if (use_allelic_data) obj@allelic_cnv_assay@assay_data else obj@cnv_assay@assay_data
  purities <- obj@purity_assay@assay_data

  # Identify sample_id column
  if (use_allelic_data) {
    samp_col <- "Sample_ID"
  } else {
    samp_col <- obj@cnv_assay@sample_id_column
    if (samp_col == "") samp_col <- "Sample_ID"
  }

  # If using non-allelic segments that have no CNt column, approximate from segmean
  if (!"CNt" %in% colnames(seg_all) && "segmean" %in% colnames(seg_all)) {
    message("CNt column absent in cnv_assay — approximating CNt = round(2^segmean * ploidy) per sample")
    seg_all_list <- lapply(unique(seg_all[[samp_col]]), function(samp) {
      s     <- seg_all[seg_all[[samp_col]] == samp, ]
      pl    <- purities$ploidy[match(samp, purities[["Sample_ID"]])]
      if (is.na(pl)) pl <- 2
      s$CNt <- pmax(0, round(2^s$segmean * pl))
      s
    })
    seg_all <- do.call(rbind, seg_all_list)
  }

  samples  <- unique(seg_all[[samp_col]])
  arm_list <- lapply(samples, function(samp) {
    samp_segs  <- seg_all[seg_all[[samp_col]] == samp, ]
    ploidy_val <- purities$ploidy[match(samp, purities[["Sample_ID"]])]
    if (is.na(ploidy_val)) ploidy_val <- 2
    arm_df     <- utiltools::compute_arm_cn(samp_segs, ploidy = ploidy_val, genome = genome)
    setNames(arm_df$mean_CNt, arm_df$arm)
  })
  names(arm_list) <- samples

  # Combine into wide matrix: arms x samples
  all_arms   <- sort(unique(unlist(lapply(arm_list, names))))
  arm_matrix <- do.call(cbind, lapply(arm_list, function(v) v[all_arms]))
  rownames(arm_matrix) <- all_arms
  colnames(arm_matrix) <- samples

  arm_assay_              <- new("DerivedAssay")
  arm_assay_@assay_type   <- "Derived"
  arm_assay_@data_format  <- "w"
  arm_assay_@assay_data   <- as.data.frame(arm_matrix)
  arm_assay_@source_assay <- if (use_allelic_data) obj@allelic_cnv_assay else obj@cnv_assay

  obj@arm_cn_assay <- AlignAssay(arm_assay_, obj@sample_info)
  obj@log <- paste(obj@log, "\n\n", Sys.time(), ";\n\t", log, sep = "")
  return(obj)
})
