library(Seurat)
library(Matrix)
ReadCB_h5 <- function(filename, use.names = TRUE, unique.features = TRUE) {
  if (!requireNamespace('hdf5r', quietly = TRUE)) {
    stop("Please install hdf5r to read HDF5 files")
  }
  if (!file.exists(filename)) {
    stop("File not found")
  }
  infile <- hdf5r::H5File$new(filename = filename, mode = 'r')
  genomes <- "matrix"
  output <- list()
  if (hdf5r::existsGroup(infile, 'matrix')) {
    # cellranger version 3
    message('CellRanger version 3+ format H5')
    if (use.names) {
      feature_slot <- 'features/name'
    } else {
      feature_slot <- 'features/id'
    }
  } else {
    message('CellRanger version 2 format H5')
    if (use.names) {
      feature_slot <- 'gene_names'
    } else {
      feature_slot <- 'genes'
    }
  }
  for (genome in genomes) {
    counts <- infile[[paste0(genome, '/data')]]
    indices <- infile[[paste0(genome, '/indices')]]
    indptr <- infile[[paste0(genome, '/indptr')]]
    shp <- infile[[paste0(genome, '/shape')]]
    features <- infile[[paste0(genome, '/', feature_slot)]][]
    barcodes <- infile[[paste0(genome, '/barcodes')]]
    sparse.mat <- sparseMatrix(
      i = indices[] + 1,
      p = indptr[],
      x = as.numeric(x = counts[]),
      dims = shp[],
      giveCsparse = FALSE
    )
    if (unique.features) {
      features <- make.unique(names = features)
    }
    rownames(x = sparse.mat) <- features
    colnames(x = sparse.mat) <- barcodes[]
    sparse.mat <- as(object = sparse.mat, Class = 'dgCMatrix')
    # Split v3 multimodal
    if (infile$exists(name = paste0(genome, '/features'))) {
      types <- infile[[paste0(genome, '/features/feature_type')]][]
      types.unique <- unique(x = types)
      if (length(x = types.unique) > 1) {
        message("Genome ", genome, " has multiple modalities, returning a list of matrices for this genome")
        sparse.mat <- sapply(
          X = types.unique,
          FUN = function(x) {
            return(sparse.mat[which(x = types == x), ])
          },
          simplify = FALSE,
          USE.NAMES = TRUE
        )
      }
    }
    output[[genome]] <- sparse.mat
  }
  infile$close_all()
  if (length(x = output) == 1) {
    return(output[[genome]])
  } else{
    return(output)
  }
}


#Files are processed with Cellbender v01
setwd("/Users/tristan/Dropbox (University of Michigan)/0_Mac_scRNA_Seq_Processing/Data/Nuclei/2022-09-21 longterm.transwell Nuclear/Sample_6696-AC-1-GEX_TGCGCGGTTT-TTTATCCTTG")
longterm.transwell.cb.early.data <- Read10X_h5("output_filtered.h5", use.names = TRUE, unique.features = TRUE)
setwd("/Users/tristan/Dropbox (University of Michigan)/0_Mac_scRNA_Seq_Processing/Data/Nuclei/2023-02-19 longterm.transwell Nuclear/Sample_7642-AC-1-GEX_ATGGAGGGAG-AATGGGTTAT")
longterm.transwell.cb.mid.data <- Read10X_h5("output_filtered.h5", use.names = TRUE, unique.features = TRUE)
setwd("/Users/tristan/Dropbox (University of Michigan)/0_Mac_scRNA_Seq_Processing/Data/Nuclei/2023-02-19 longterm.transwell Nuclear/Sample_7642-AC-2-GEX_AAGGGCCGCA-GAGGAATCAG")
longterm.transwell.cb.late.data <- Read10X_h5("output_filtered.h5", use.names = TRUE, unique.features = TRUE)


longterm.transwell.early.cb <- CreateSeuratObject(counts = longterm.transwell.cb.early.data, project = "longterm.transwell CellBender", min.cells = 3, min.features = 200)
longterm.transwell.mid.cb <- CreateSeuratObject(counts = longterm.transwell.cb.mid.data, project = "longterm.transwell CellBender", min.cells = 3, min.features = 200)
longterm.transwell.late.cb <- CreateSeuratObject(counts = longterm.transwell.cb.late.data, project = "longterm.transwell CellBender", min.cells = 3, min.features = 200)
longterm.transwell.early.cb <- RenameCells(longterm.transwell.early.cb, add.cell.id = "E")
longterm.transwell.mid.cb <- RenameCells(longterm.transwell.mid.cb, add.cell.id = "M")
longterm.transwell.late.cb <- RenameCells(longterm.transwell.late.cb, add.cell.id = "L")

longterm.transwell.early.cb <- AddMetaData(longterm.transwell.early.cb, col.name = "timing", "early")
longterm.transwell.mid.cb <- AddMetaData(longterm.transwell.mid.cb, col.name = "timing", "mid")
longterm.transwell.late.cb <- AddMetaData(longterm.transwell.late.cb, col.name = "timing", "late")
longterm.transwell.early.cb[["percent.mt"]] <- PercentageFeatureSet(longterm.transwell.early.cb, pattern = "^MT-")
longterm.transwell.mid.cb[["percent.mt"]] <- PercentageFeatureSet(longterm.transwell.mid.cb, pattern = "^MT-")
longterm.transwell.late.cb[["percent.mt"]] <- PercentageFeatureSet(longterm.transwell.late.cb, pattern = "^MT-")
longterm.transwell.early.cb[["percent.ribo"]] <- PercentageFeatureSet(longterm.transwell.early.cb, pattern = "^RP[SL][[:digit:]]")
longterm.transwell.mid.cb[["percent.ribo"]] <- PercentageFeatureSet(longterm.transwell.mid.cb, pattern = "^RP[SL][[:digit:]]")
longterm.transwell.late.cb[["percent.ribo"]] <- PercentageFeatureSet(longterm.transwell.late.cb, pattern = "^RP[SL][[:digit:]]")
setwd("~/Dropbox (University of Michigan)/0_Mac_scRNA_Seq_Processing/Output/2024-01-11 longterm.transwell In Vitro")
longterm.transwell.combined <- merge(longterm.transwell.early.cb, c(longterm.transwell.mid.cb, longterm.transwell.late.cb))
longterm.transwell.combined$timing <- factor(longterm.transwell.combined$timing, levels = c("early", "mid", "late"))
pdf(file.path("./", paste0("Pre QC", ".pdf")), w=11, h=8.5)
VlnPlot(longterm.transwell.combined, group.by = "timing", features = c("nFeature_RNA", "nCount_RNA", "percent.mt", "percent.ribo"), ncol = 4)
dev.off()
longterm.transwell.combined <- subset(longterm.transwell.combined, subset = nFeature_RNA > 500 & nFeature_RNA < 7000 & percent.mt < 5)
pdf(file.path("./", paste0("Post QC", ".pdf")), w=11, h=8.5)
VlnPlot(longterm.transwell.combined, features = c("nFeature_RNA", "nCount_RNA", "percent.mt", "percent.ribo"),group.by = "timing", ncol = 4)
dev.off()

longterm.transwell.combined <- SplitObject(longterm.transwell.combined, split.by = "timing")
for (i in seq_along(longterm.transwell.combined)) {
  longterm.transwell.combined[[i]] <- NormalizeData(longterm.transwell.combined[[i]]) %>% FindVariableFeatures()
}
features <- SelectIntegrationFeatures(longterm.transwell.combined)
for (i in seq_along(along.with = longterm.transwell.combined)) {
  longterm.transwell.combined[[i]] <- ScaleData(longterm.transwell.combined[[i]], features = features) %>% RunPCA(features = features)
}
anchors <- FindIntegrationAnchors(longterm.transwell.combined, anchor.features = features, reduction = "rpca", dims = 1:30)
longterm.transwell.combined.integrated <- IntegrateData(anchors, dims = 1:30)
DefaultAssay(longterm.transwell.combined.integrated) <- "integrated"
s.genes <- cc.genes$s.genes
g2m.genes <- cc.genes$g2m.genes
longterm.transwell.combined.integrated <- ScaleData(longterm.transwell.combined.integrated)
longterm.transwell.combined.integrated <- RunPCA(longterm.transwell.combined.integrated)
ElbowPlot(longterm.transwell.combined.integrated, ndims = 50)
longterm.transwell.combined.integrated <- RunUMAP(longterm.transwell.combined.integrated, dims = 1:12, reduction.name = "umap", return.model = TRUE)
longterm.transwell.combined.integrated <- FindNeighbors(longterm.transwell.combined.integrated, dims = 1:12)
longterm.transwell.combined.integrated <- FindClusters(longterm.transwell.combined.integrated, resolution = 0.4)
pdf(file.path("./", paste0("Louvain", ".pdf")), w=11, h=8.5)
DimPlot(longterm.transwell.combined.integrated, label = TRUE, pt.size = 0.5)
dev.off()

###Figure 2B Left Panel
pdf(file.path("./", paste0("Louvain by Timing", ".pdf")), w=11, h=8.5)
DimPlot(longterm.transwell.combined.integrated, label = TRUE, group.by = "timing", pt.size = 0.5)
dev.off()
DefaultAssay(longterm.transwell.combined.integrated) <- "RNA"
longterm.transwell.combined.integrated <- NormalizeData(longterm.transwell.combined.integrated)
longterm.transwell.combined.integrated <- JoinLayers(longterm.transwell.combined.integrated)


##Load Reference Data and Map In Vitro Data
clustered.colon <- readRDS("~/Dropbox (University of Michigan)/0_Mac_scRNA_Seq_Processing/Data/Public/Colon/clustered_colon_object.rds")
clustered.colon <- RunUMAP(clustered.colon, reduction = "pca", dims = 1:30, return.model = TRUE)

pdf(file.path("./", paste0("Reference Louvain", ".pdf")), w=11, h=8.5)
DimPlot(clustered.colon, label = TRUE, pt.size = 0.5, group.by = "CellType")
dev.off()

DefaultAssay(clustered.colon) <- "decontXcounts"
clustered.colon <- NormalizeData(clustered.colon)
DefaultAssay(longterm.transwell.combined.integrated) <- "RNA"
longterm.transwell.combined.integrated <- NormalizeData(longterm.transwell.combined.integrated)

common.features <- intersect(rownames(clustered.colon), rownames(longterm.transwell.combined.integrated))
length(x = common.features)

clustered.colon.anchors <- FindTransferAnchors(
  reference = clustered.colon,
  query = longterm.transwell.combined.integrated,
  reference.assay = "decontXcounts",
  query.assay = "RNA",
  features = common.features,
  reference.reduction = "pca"
)
#predictions <- TransferData(anchorset = clustered.colon.anchors, refdata = clustered.colon$CellType , dims = 1:30)
#longterm.transwell.combined.integrated <- AddMetaData(longterm.transwell.combined.integrated, metadata = predictions)

invitro.mapped.invivo.epithelium <- MapQuery(
  anchorset = clustered.colon.anchors,
  query = longterm.transwell.combined.integrated,
  reference = clustered.colon,
  refdata = "CellType",
  reference.reduction = "pca", 
  reduction.model = "umap",
  
)

####Figure 2A Left Panel
write.csv(table(clustered.colon$CellType), "ReferenceCellTypeAccounting.csv")

####Figure 2A Right Panel
write.csv(table(invitro.mapped.invivo.epithelium$predicted.id, invitro.mapped.invivo.epithelium$timing), "LongTermCulturePredictedIDxTiming.csv")

clustered.colon$id <- 'reference'
invitro.mapped.invivo.epithelium$id <- 'query'
refquery <- merge(clustered.colon, invitro.mapped.invivo.epithelium)
refquery[["umap"]] <- merge(clustered.colon[["umap"]], invitro.mapped.invivo.epithelium[["ref.umap"]])

#Figure 2B Right Panel
pdf(file.path("./", paste0("In Vitro MapQuery to Epithelium Integrated UMAPs Merge Predicted ID with Legend", ".pdf")), w=11, h=8.5)
DimPlot(invitro.mapped.invivo.epithelium, reduction = "umap", group.by = "predicted.id", label = TRUE,
        label.size = 3, repel = TRUE) + ggtitle("Query transferred labels") + NoAxes()
dev.off()


genes.of.interest <- c(
  "SMOC2", "RGMB", "ASCL2", "LGR5","CFTR", "ARID5B",
  "MKI67", "TOP2A","CA7", "TFF3", "KRT8", "KRT18","IGFBP2", "MUC5B",  
  "MUC4","MUC2", "CAPN9","KRT20", "CEACAM1", "ATP8A1", "NR1H4",  "SLC26A3","PTPRR", "CA1",  "CLCA4", "TJP1", "OCLN", "CLDN4"
)



Dotplot_Zhiwei_Version <- function(seurat_object, gene_list, grouping) {
  DotPlot(seurat_object, features = gene_list,  dot.scale = 17, scale = TRUE, group.by = grouping) + RotatedAxis() +
    geom_point(aes(size=pct.exp), shape = 21, colour="black", stroke=0.4) +
    scale_colour_distiller(palette = "YlGnBu", direction = 1) +
    guides(size=guide_legend(title = "Percent Expressed",override.aes=list(shape=21, colour="black", fill="black"))) +
    labs(y=NULL, x= NULL) +
    guides(color = guide_colourbar(title = "Scaled Expression", ticks = TRUE, frame.colour = "black")) +
    theme(axis.line.x.bottom = element_blank(),axis.line.y.left = element_blank())+
    theme(panel.border=element_rect(colour="black",fill=NA,size=0.8))
}

longterm.transwell.combined.transferred <- readRDS("~/Dropbox (University of Michigan)/0_Mac_scRNA_Seq_Processing/RObjects/longterm.transwell/longterm.transwellInVitroNuclearCellbenderv01Feb2024WithLT.RDS")
clustered.colon <- readRDS("~/Dropbox (University of Michigan)/0_Mac_scRNA_Seq_Processing/Data/Public/Colon/clustered_colon_object.rds")

Idents(longterm.transwell.combined.transferred) <- "predicted.id"
longterm.transwell.combined.transferred <- RenameIdents(longterm.transwell.combined.transferred, c("Enterocytes" = "Colonocytes", "Immature Enterocytes" = "Immature Colonocytes", "Best4+ Enterocytes" = "BEST4+ Colonocytes"))
longterm.transwell.combined.transferred <- AddMetaData(longterm.transwell.combined.transferred, col.name = "predicted.id", Idents(longterm.transwell.combined.transferred))
longterm.transwell.combined.transferred$predicted.id <- factor(longterm.transwell.combined.transferred$predicted.id, levels = c("Stem", "TA1", "CyclingTA 1", "CyclingTA 2", "BEST4+ Colonocytes", "Immature Goblet", "Goblet", "Immature Colonocytes", "Colonocytes"))
Idents(clustered.colon) <- "CellType"                                                                                                                
clustered.colon <- subset(clustered.colon, idents = c("TA2", "Enteroendocrine", "Tuft"), invert = TRUE)
clustered.colon <- RenameIdents(clustered.colon, c("Enterocytes" = "Colonocytes", "Immature Enterocytes" = "Immature Colonocytes", "Best4+ Enterocytes" = "BEST4+ Colonocytes"))
clustered.colon <- AddMetaData(clustered.colon, col.name = "CellType", Idents(clustered.colon))
clustered.colon$CellType <- factor(clustered.colon$CellType, levels = c("Stem", "TA1", "CyclingTA 1", "CyclingTA 2", "BEST4+ Colonocytes", "Immature Goblet", "Goblet", "Immature Colonocytes", "Colonocytes"))


######Figure 2C
pdf(file.path("./", paste0("longterm.transwell's Genes on longterm.transwell's Data", ".pdf")), w=17, h=6.5)
Dotplot_Zhiwei_Version(longterm.transwell.combined.transferred, genes.of.interest, "predicted.id") + theme(axis.text.x = element_text(face = "italic", size = 14))
dev.off()
pdf(file.path("./", paste0("longterm.transwell's Genes on Reference Data", ".pdf")), w=17, h=6.5)
Dotplot_Zhiwei_Version(clustered.colon, genes.of.interest, "CellType") + theme(axis.text.x = element_text(face = "italic", size = 14))
dev.off()