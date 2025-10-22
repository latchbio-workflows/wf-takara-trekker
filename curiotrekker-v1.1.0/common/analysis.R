rm(list=ls())
library(Seurat)
library(Matrix)
library(sceasy)

options(future.globals.maxSize = 5000 * 1024^2)

############ FUNCTIONS #############
add_spatial<-function(seurato, matched_barcode){
  beads_ordered <- Cells(seurato)
  seurato[["SPATIAL"]] <- CreateDimReducObject(embeddings = as.matrix(matched_barcode)[beads_ordered,c(1,2)],
                                               key = "SPATIAL_", assay = DefaultAssay(seurato))
  coords = data.frame(x=-matched_barcode[beads_ordered, 2], y=matched_barcode[beads_ordered, 1],
                      row.names=beads_ordered, stringsAsFactors=FALSE)
  seurato@images$slice1 = new(Class = "SlideSeq", assay = "Spatial", key = "slice1_", coordinates = coords)
  return(seurato)
}

# adjust coord for scanpy
flip_spatial <- function(seurato){
  coord = data.frame("SPATIAL_1"=seurato[["SPATIAL"]]@cell.embeddings[,1],"SPATIAL_2"=-seurato[["SPATIAL"]]@cell.embeddings[,2])
  beads_ordered = Cells(seurato)
  seurato[["SPATIAL"]] = CreateDimReducObject(embeddings = as.matrix(coord)[beads_ordered,c(1,2)],key = "SPATIAL_", assay = DefaultAssay(seurato))
  seurato
}

gen_markers_bycluster<-function(variable_features_cluster){
  markers_bycluster<-lapply(unique(variable_features_cluster$cluster), function(x){
    genes<-variable_features_cluster[variable_features_cluster$cluster==x,]
    genes.top<-genes[genes$p_val_adj<0.05,]
    genes.top<-genes.top[order(genes.top$avg_log2FC, decreasing = T),]
  });names(markers_bycluster)<-unique(variable_features_cluster$cluster)
  return(markers_bycluster)
}

# translate cell barcode from tenx catpure oligo to polyT oligo
translate_cellbarcode <- function(whitelist, positioned_coord){
  row.names(whitelist) <- whitelist$V2
  positioned_coord$remapped <- whitelist[positioned_coord$cell_bc,"V1"]
  positioned_coord$remapped_modified <- paste0(positioned_coord$remapped,"-1")
  row.names(positioned_coord) <- positioned_coord$remapped_modified
  return(positioned_coord)
}

# add spatial coord to seurat object
gen_matched_barcode <- function(positioned_coord){
  matched_barcode <- positioned_coord[,c("x_um","y_um")]
  colnames(matched_barcode) <- c("SPATIAL_1","SPATIAL_2")
  return(matched_barcode)
}

# add confidence of the positioning to seurat object
add_positioning_confidence <- function(seurato, positioned_coord){
  num_clusters <- positioned_coord[,c("number_clusters"), drop=FALSE]
  seurato <- AddMetaData(seurato, col.name = "number_clusters", num_clusters[Cells(seurato),"number_clusters"])
  return(seurato)
}

# run analysis
analyze <- function(obj, res=0.2, n.epochs=NULL) {
  obj <- Seurat::SCTransform(obj, assay="RNA", ncells=1000, verbose=T, conserve.memory=T)
  obj <- Seurat::RunPCA(obj, verbose=T)
  npc <- ncol(Loadings(obj, reduction="pca"))
  ndim <- min(30, npc)
  obj <- Seurat::RunUMAP(obj, dims=1:ndim)
  obj <- Seurat::FindNeighbors(obj, dims=1:ndim)
  obj <- Seurat::FindClusters(obj, resolution=res)
  obj
}

# add metadata
add_meta <- function(obj) {
  obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = "^(MT-|mt-)")
  obj <- AddMetaData(obj, log(obj$nCount_RNA,base=10), col.name = c("log10_nCount_RNA"))
  obj <- AddMetaData(obj, log(obj$nFeature_RNA,base=10), col.name = c("log10_nFeature_RNA"))
  obj
}

# organize spatially variable features obtained via moransi
organize_spatial_features_moransi <- function(seurato){
  variable_features_moransi <- seurato@assays$SCT@meta.features
  variable_features_moransi <- variable_features_moransi[,grep("^[Mm]orans",colnames(variable_features_moransi))]
  variable_features_moransi <- variable_features_moransi[!is.na(variable_features_moransi$MoransI_observed),]
  variable_features_moransi <- variable_features_moransi[order(variable_features_moransi$moransi.spatially.variable.rank),]
  return(variable_features_moransi)
}

# import expression tables from snRNAseq pipeline analysis
import_tenx_expression_table <- function(datadir){
  filtered_feature_bc_matrix <- Read10X(datadir)
  matched_sobj <- CreateSeuratObject(counts = filtered_feature_bc_matrix, project = sample_ID, min.cells = 0, min.features = 0)
  return(matched_sobj)
}

import_multiome_expression_table <- function(datadir){
  filtered_feature_bc_matrix <- Read10X(datadir)
  matched_sobj <- CreateSeuratObject(counts = filtered_feature_bc_matrix$`Gene Expression`, project = sample_ID, min.cells = 0, min.features = 0)
  return(matched_sobj)
}

import_rhap_expression_table <- function(datadir, barcodedir){
  mtx <- readMM(file.path(datadir, "matrix.mtx.gz"))
  features <- read.table(file.path(datadir, "features.tsv.gz"), header = FALSE)
  barcodes_seq <- read.table(file.path(barcodedir, paste0(sample_ID, "_barcodes_perPublicFxn.tsv")), header = FALSE)
  rownames(mtx) <- features$V1
  colnames(mtx) <- barcodes_seq$V1
  matched_sobj <- CreateSeuratObject(mtx)
  return(matched_sobj)
}

# import spatial coordinates
import_spatial_coord <- function(assay, outdir, scriptsdir){
  coord <- read.table(file.path(outdir, paste0("coords_", sample_ID,".txt")))
  if (length(grep(assay, c("TrekkerC")))){
    tenx_whitelist <- read.table(file.path(scriptsdir, "cellbarcode_whitelists", "Aug_2023_TrekkerC_3M-february-2018.txt.gz"))
    coord <- translate_cellbarcode(tenx_whitelist, coord)
    return(coord)
  }else if (length(grep(assay, c("TrekkerCX")))){
    tenx_whitelist <- read.table(file.path(scriptsdir, "cellbarcode_whitelists", "Apr_2024_TrekkerCX_3M-3pgex-may-2023.txt.gz"))
    coord <- translate_cellbarcode(tenx_whitelist, coord)
    return(coord)
  }else if (length(grep(assay, c("TrekkerR","TrekkerU_R","TrekkerU_S","TrekkerU_P")))){
    rownames(coord) <- coord$cell_bc
    return(coord)
  }else if (length(grep(assay, c("TrekkerU_C","TrekkerU_CX","TrekkerU_M", "TrekkerF")))){
    rownames(coord) <- paste0(coord$cell_bc, "-1")
    return(coord)
  }else{
    stop(paste0("Unrecognized single cell platform: ", assay, 
    ".\nPlease choose among: TrekkerU_C, TrekkerU_CX, TrekkerU_R, TrekkerC, TrekkerCX, TrekkerR, TrekkerU_M, TrekkerU_S, TrekkerU_P, TrekkerF."))
  }
}

# output expression tables in sparse matrix format
output_sparse_matrix <- function(sample_id, sobj, coords, suffix1, outputDir){
  spatial_coord=coords[row.names(coords)%in%Cells(sobj),]
  Matrix::writeMM(sobj[["RNA"]]@counts, file.path(outputDir, paste0(sample_id, "_", "MoleculesPer", suffix1, ".mtx")))
  write(x = rownames(sobj[["RNA"]]@counts), file = file.path(outputDir, paste0(sample_id, "_", "genes", suffix1, ".tsv")))
  write(x = colnames(sobj[["RNA"]]@counts), file = file.path(outputDir, paste0(sample_id, "_", "barcodes", suffix1, ".tsv")))
  write.csv(spatial_coord, file.path(outputDir, paste0(sample_id, "_", "Location", suffix1, ".csv")), quote = F)
}

# summarize positioning rate
summarize_positioning <- function(sobj, nnuclei){
  counts_clusters <- table(sobj$number_clusters)
  with_invalid_spatial_barcodes = as.integer(nnuclei)-sum(counts_clusters)
  counts_clusters <- append(with_invalid_spatial_barcodes , counts_clusters)
  names(counts_clusters)[1] <- -1
  # consolidate positionning confidence
  if(max(as.numeric(names(counts_clusters)))>3){
    message("Max number of spatial coords identified per nuclei is at least 4.\nConsolidating nulei with at least 4...")
    counts_clusters_c <- counts_clusters[as.numeric(names(counts_clusters))<=3]
    counts_clusters_c[">=4"]<-sum(counts_clusters[as.numeric(names(counts_clusters))>3])
  }else{
    message("Max number of spatial coord identified per nuclei is fewer than 4")
    counts_clusters_c <- counts_clusters
    counts_clusters_c[">=4"]<-0
  }
  names(counts_clusters)[1] <- "with_invalid_spatial_barcodes"
  names(counts_clusters_c)[1] <- "with_invalid_spatial_barcodes"
  return(list(counts_clusters, counts_clusters_c))
}
#################################################################
message("################### INPUT CHECKS #####################")
#################################################################
args = commandArgs(trailingOnly=TRUE);print(args);print(length(args))
if (length(args)!=7) {
  stop("sample ID, 
	single cell assay platform, 
	scripts folder, 
	folder containing single cell expression matrix, 
	misc folder, 
	output folder,
        profile conda path - are required as input arguments", call.=FALSE)
} else  {
  sample_ID = args[1]
  scPlatform = args[2]
  scriptsdir = args[3]
  scdir = args[4]
  miscdir = args[5]
  outdir = args[6]
  profile_conda_path = args[7] 
}
intermediates_dir <- file.path(outdir,"intermediates")
dir.create(intermediates_dir)

library(reticulate)
reticulate::use_condaenv(profile_conda_path, required = TRUE)

#################################################################
message("### Import expression table from snRNAseq analysis ###")
#################################################################
if (length(grep(scPlatform, c("TrekkerU_C","TrekkerU_CX","TrekkerC","TrekkerCX","TrekkerF","TrekkerU_S","TrekkerU_P")))){
  matched_sobj <- import_tenx_expression_table(scdir)
}else if(length(grep(scPlatform, c("TrekkerU_M")))){
  matched_sobj <- import_multiome_expression_table(scdir)
}else if (length(grep(scPlatform, c("TrekkerU_R","TrekkerR")))){
  matched_sobj <- import_rhap_expression_table(scdir, miscdir)
}else{
  stop(paste0("Unrecognized single cell platform: ", scPlatform, 
  ".\nPlease choose among: TrekkerU_C, TrekkerU_CX, TrekkerU_R, TrekkerC, TrekkerCX, TrekkerR, TrekkerU_M, TrekkerU_S, TrekkerU_P, TrekkerF."))
}

TotalNuclei <- length(Cells(matched_sobj))
message("Total nuclei from snRNAseq pipeline analysis: ", TotalNuclei)

#################################################################
message("############## Import spatial coordinates #############")
#################################################################
coord <- import_spatial_coord(scPlatform, outdir, scriptsdir)
matched_barcode <- gen_matched_barcode(coord)
print(head(matched_barcode))

#################################################################
message("########## Combine spatial with expression ############")
#################################################################
# combine spatial with expression
matched_sobj <- subset(matched_sobj, cells = rownames(matched_barcode))
matched_sobj <- add_spatial(matched_sobj, matched_barcode)
matched_sobj <- add_positioning_confidence(matched_sobj, coord)
rm("coord")

#################################################################
message("########## Summarize positioning confidence ###########")
#################################################################
nclusters_summary <- summarize_positioning(matched_sobj, TotalNuclei)

write.table(t(as.data.frame(nclusters_summary[[1]])), file.path(miscdir, paste0(sample_ID,"_summary_position_conf.txt")), quote=FALSE, sep="\t", row.names = FALSE)
write.table(t(as.data.frame(nclusters_summary[[2]])), file.path(miscdir, paste0(sample_ID,"_summary_position_conf_consolidated.txt")), quote=FALSE, sep="\t", row.names = FALSE)

##################################################################
message("##################### Run analysis #####################")
##################################################################
matched_sobj <- add_meta(matched_sobj)
matched_sobj <- analyze(matched_sobj, res=0.2)
variable_features_cluster <- FindAllMarkers(matched_sobj, assay = "SCT", only.pos =T)

message("# Generate Positioned and Conf Positioned Seurat objects #")
matched_sobj_pos <- subset(matched_sobj, cells=Cells(matched_sobj)[matched_sobj$number_clusters>0])
message("Number of postioned nuclei: ", length(Cells(matched_sobj_pos)))

matched_sobj_pos_conf <- subset(matched_sobj_pos, cells=Cells(matched_sobj_pos)[matched_sobj_pos$number_clusters==1])
message("Number of confidently positioned nuclei: ", (length(Cells(matched_sobj_pos_conf))))

## re-find spatially variable features on conf positioned nuclei
matched_sobj_pos_conf <- FindSpatiallyVariableFeatures(matched_sobj_pos_conf, assay="SCT", slot = "scale.data",
                                                      features = VariableFeatures(matched_sobj_pos_conf)[1:200],
                                                      selection.method = "moransi", x.cuts = 100, y.cuts = 100,
                                                      verbose = TRUE, nfeatures=200)
variable_features_moransi <- organize_spatial_features_moransi(matched_sobj_pos_conf)

###################################################################
message("##################### OUTPUT ###########################")
###################################################################
message("################# Save Seurat objects ##################")
saveRDS(matched_sobj, file.path(intermediates_dir, paste0(sample_ID, "_seurat_spatial.rds")))
saveRDS(matched_sobj_pos, file.path(intermediates_dir, paste0(sample_ID, "_Positioned_seurat_spatial.rds")))
saveRDS(matched_sobj_pos_conf, file.path(outdir, paste0(sample_ID, "_ConfPositioned_seurat_spatial.rds")))

message("################ Save matched H5AD objects #############")
### adjust spatial coord before converting to h5ad object
matched_sobj <- flip_spatial(matched_sobj)
matched_sobj_pos <- flip_spatial(matched_sobj_pos)
matched_sobj_pos_conf <- flip_spatial(matched_sobj_pos_conf)
sceasy::convertFormat(matched_sobj, from="seurat", to="anndata", outFile=file.path(intermediates_dir, paste0(sample_ID, "_anndata_matched.h5ad")))
sceasy::convertFormat(matched_sobj_pos, from="seurat", to="anndata", outFile=file.path(intermediates_dir, paste0(sample_ID, "_Positioned_anndata_matched.h5ad")))
sceasy::convertFormat(matched_sobj_pos_conf, from="seurat", to="anndata", outFile=file.path(outdir, paste0(sample_ID, "_ConfPositioned_anndata_matched.h5ad")))

message("################## Save sparse matrices ################")
matched_coords <- as.data.frame(matched_sobj[["SPATIAL"]]@cell.embeddings)
output_sparse_matrix(sample_ID, matched_sobj, matched_coords, "_Nuclei", intermediates_dir)
output_sparse_matrix(sample_ID, matched_sobj_pos, matched_coords, "_PositionedNuclei", intermediates_dir)
output_sparse_matrix(sample_ID, matched_sobj_pos_conf, matched_coords, "_ConfPositionedNuclei", outdir)

message("################## Save variable genes #################")
write.table(variable_features_moransi, file.path(outdir, paste0(sample_ID, "_variable_features_spatial_moransi.txt")), quote = F, sep="\t")
write.csv(variable_features_cluster, file.path(outdir, paste0(sample_ID, "_variable_features_clusters.csv")), quote=F)

