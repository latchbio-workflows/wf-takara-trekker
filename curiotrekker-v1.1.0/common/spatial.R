rm(list=ls())
############### PACKAGES ###############
library(dbscan)
library(dplyr)
library(parallel)
library(ggplot2)
library(ggthemes)
library(scales)
library(ggpubr)
library(purrr)
library(magrittr)

################ FUNCTIONS ###############
gen_NucleiPlot <- function(nuclei_toplot, plotdir, coord_table, cb_sb_umi_table){
  lapply(nuclei_toplot, function(x){
    cell_bc <- x;#print(cell_bc)
    coord_x <- coord_table[coord_table[,"cell_bc"]==cell_bc, "x_um"]
    coord_y <- coord_table[coord_table[,"cell_bc"]==cell_bc, "y_um"]
    cell <- cb_sb_umi_table %>% filter(CB == cell_bc)
    db <- dbscan::dbscan(cell[3:4], eps = eps, minPts = minPts, weights = cell$nUMI)

    cell$cluster <- db$cluster
    number_clusters <- max(cell$cluster)

    cell <- cell[order(cell$nUMI),]
    low = min(cell$nUMI);high = max(cell$nUMI)
    midpt = 0.5*(low+high)
    if(low==high){
      bounds=c(low)
    }else{
      bounds=seq(low, high, length.out=5)
    }
    centroids <- aggregate(. ~ cluster, data = cell[, c("x_um","y_um","cluster")], FUN = median)
    centroids <- centroids[centroids$cluster>0,]

    p <- ggplot(cell, aes(x = x_um, y = y_um, colour = nUMI))+
     geom_point(alpha = 0.4, size = 1)+
     theme_few()+
     xlab("")+ylab("")+
     ggtitle(paste0(cell_bc, " (", number_clusters,")"))+
     coord_fixed(ratio = 1)+
     scale_color_gradient2(low = "gray", mid = "darkblue", high = "red", midpoint = midpt,
                          limits = c(low, high),
                          breaks = bounds,
                          labels = sprintf("%.1f", bounds))+
     annotate("text", label = c("*", rep("-", nrow(centroids)))[1:nrow(centroids)], x=centroids$x_um+300, y=centroids$y_um, size = 6, colour = "black", fontface = "bold")
     cell$order <- seq(nrow(cell),1, by=-1)

    q <- ggplot(cell, aes(x=order, y=nUMI))+
     geom_line()+
     geom_point()+
     theme_few()+
     xlab("Beadbarcode sorted by decreasing UMI")+
     ylab("nUMI")+
     scale_x_continuous(trans='log2', breaks = trans_breaks("log2", function(x) 2^x),
                        labels = trans_format("log2", math_format(2^.x)))+
     theme(plot.margin = margin(0.2, 0.2, 0.3, 0.3, "in"), axis.title.x=element_text(size=10))

    plt <- ggarrange(p, q, nrow = 1, ncol = 2, widths=c(3,2))
    ggsave(file.path(plotdir, paste0(x, ".jpeg")), plot = plt, width = 10, height = 6)
  })
}

##################################################
message("########### INPUT CHECKS ###############")
##################################################
args = commandArgs(trailingOnly=TRUE);print(args);print(length(args))
if (length(args)!=6) {
  stop("Sample ID, Input dir, Output dir, sc Platform, Subsample, and Cores - are needed as input arguments", call.=FALSE)
} else  {
  sample_id = args[1]
  in_dir = args[2] #misc
  out_dir = args[3] #output
  scPlatform = args[4]
  subsample = args[5]
  cores = as.integer(args[6])
}

##################################################
message("############ OUTPUT PATHS #############")
##################################################
coords_output_path <- file.path(out_dir, paste0("coords_", sample_id, ".txt"))
cell_bc_plots_path <- file.path(out_dir, "cell_bc_plots")
general_plots_path <- file.path(out_dir, "plots")

dir.create(cell_bc_plots_path)
dir.create(general_plots_path)

##################################################
message("############## PARAMETERS #############")
##################################################
nUMI = 256
S = 0.647 # pixel to um  (10 x 10 mm trekker tile)
eps = 50

if (length(grep(scPlatform, c("TrekkerU_C","TrekkerU_CX", "TrekkerC", "TrekkerCX", "TrekkerF")))){
  print(scPlatform)
  minPts_vec = c(4:15)
}else if(length(grep(scPlatform, c("TrekkerR")))){
  print(scPlatform)
  minPts_vec = seq(9,31,by=2)
}else if (length(grep(scPlatform, c("TrekkerU_R")))){
  print(scPlatform)
  minPts_vec = seq(9,31,by=2)
}else if (length(grep(scPlatform, c("TrekkerU_M")))){
  print(scPlatform)
  minPts_vec = seq(4,26,by=2)
}else if (length(grep(scPlatform, c("TrekkerU_S","TrekkerU_P")))){
  print(scPlatform)
  minPts_vec = seq(4,60,by=2)
}else {
  stop(paste0("Unrecognized single cell platform: ", scPlatform,
  ".\nPlease choose among: TrekkerU_C, TrekkerU_CX, TrekkerU_R, TrekkerC, TrekkerCX, TrekkerR, TrekkerU_M, TrekkerU_S, TrekkerU_P, TrekkerF."))
}

print("range of minPts to perform sweep:") 
print(minPts_vec)

##################################################
message("############# LOAD DATA ###############")
##################################################
start.time <- Sys.time();print(start.time)
sb_whitelist <- read.delim(file.path(in_dir, paste0("df_whitelist_", sample_id, ".txt")), sep = ",")
sb_matched <- read.csv(file.path(in_dir, paste0("matching_result_", sample_id, ".csv")))
end.time <- Sys.time()
time.taken <- round(end.time - start.time, 2);print(time.taken)

##################################################
message("############# DATA SETUP ###############")
##################################################
start.time <- Sys.time();print(start.time)
# scale coordinates to microns
sb_matched$x_um <- sb_matched$xcoord*S
sb_matched$y_um <- sb_matched$ycoord*S
# clean up data frame (get rid of unscaled coordinates)
sb_matched <- sb_matched %>% dplyr::select(matched_beadbarcode, Illumina_barcode, x_um, y_um)

# merge matching results with whitelist
cb_sb_spatial_data <- merge(sb_matched, sb_whitelist, by.x = "Illumina_barcode", by.y = "SB")
# remove non-distinct rows (if there are any, there technically shouldn't be)
cb_sb_spatial_data <- cb_sb_spatial_data %>% distinct()
# cell barcode - spatial barcode combinations 
cb_sb_spatial_data <- cb_sb_spatial_data[order(cb_sb_spatial_data$nUMI), ]
## collapse illumunia_barcode into matched_beadbarcode and recalculate nUMI
cb_sb_spatial_data_collapse <- aggregate(cb_sb_spatial_data$nUMI, list(cb_sb_spatial_data$matched_beadbarcode), FUN=sum) 
names(cb_sb_spatial_data_collapse) <- c("matched_beadbarcode", "nUMI_collapsed")
coordinates <- cb_sb_spatial_data %>% dplyr::select(matched_beadbarcode, x_um, y_um)
cb_sb_spatial_data_collapse <- merge(cb_sb_spatial_data_collapse, coordinates, by = "matched_beadbarcode", all = FALSE)
cb_sb_spatial_data_collapse <- cb_sb_spatial_data_collapse[!duplicated(cb_sb_spatial_data_collapse),]

##################################################
message("#### REMOVE SB WITH VERY HIGH UMIS ####")
##################################################
cb_sb_spatial_data_collapse_filtered <- cb_sb_spatial_data_collapse %>% dplyr::filter(nUMI_collapsed < nUMI)
cb_sb_spatial_data_filtered_by_total <- merge(cb_sb_spatial_data_collapse_filtered, cb_sb_spatial_data, by = "matched_beadbarcode")
cb_sb_spatial_data_filtered_by_total <- cb_sb_spatial_data_filtered_by_total %>% dplyr::select(matched_beadbarcode,
                                                                                               nUMI_collapsed,
                                                                                               x_um.x,
                                                                                               y_um.x,
                                                                                               Illumina_barcode,
                                                                                               nUMI,
                                                                                               CB
)
names(cb_sb_spatial_data_filtered_by_total) <- c("matched_beadbarcode","nUMI_collapsed","x_um","y_um",
                                                 "Illumina_barcode","nUMI","CB")
end.time <- Sys.time()
time.taken <- round(end.time - start.time, 2);print(time.taken)
#saveRDS(cb_sb_spatial_data_filtered_by_total, paste0(run, "_cb_sb_spatial_data_filtered_by_total.rds"))

##################################################
message("### RUN DBSCAN with minPts = ",minPts_vec," ###")
##################################################
print(paste0("cores=", cores))
normalize = F
rpm = F
data.list_split = split(cb_sb_spatial_data_filtered_by_total, cb_sb_spatial_data_filtered_by_total$CB)
if (normalize) {data.list_split%<>%resample.normalize}
total_cells <- length(data.list_split);print(total_cells)

set.seed(123)
if (subsample == "yes") {
   subsample_nuclei <- max(5000, floor(total_cells / 5))
   print(subsample_nuclei)
   sweep_cell_bcs <- sample(seq_along(data.list_split), size = subsample_nuclei)
   data.list <- data.list_split[sweep_cell_bcs]
   print(paste0("Nuclei Subsampled to ", subsample_nuclei))
} else {
   data.list <- data.list_split
}

#Do a grid search
eps.vec = c(50)
params = expand.grid(eps.vec,minPts_vec) ; colnames(params) = c("eps","minPts")

start.time <- Sys.time();print(start.time)
mat = mclapply(1:nrow(params), function(i) {
  eps = params$eps[[i]] ; minPts = params$minPts[[i]]
  m = data.list %>% map_lgl(~max(dbscan::dbscan(.[c("x_um","y_um")], eps=eps, minPts=minPts, weights=.$nUMI)$cluster) == 1)
  p = data.list %>% map_lgl(~max(dbscan::dbscan(.[c("x_um","y_um")], eps=eps, minPts=minPts, weights=.$nUMI)$cluster) >= 1)
  return(round(c(eps, minPts, 100 * (sum(m) / length(m)), 100 * (sum(p) / length(m))), 2))
},mc.cores=cores) %>% {do.call(rbind,.)} %>% as.data.frame ; colnames(mat) = c("eps","minPts","pctConfPostioned", "pctPostioned")
write.csv(mat, file.path(general_plots_path, "summary_minPts.csv"), row.names = FALSE, quote = FALSE)
print(mat)
mat$is.max = mat$pctConfPostioned==max(mat$pctConfPostioned)

if(rpm){return(mat$pctConfPostioned[mat$is.max][[1]])}
end.time <- Sys.time()
time.taken <- round(end.time - start.time, 2);print(time.taken)

####################################################
message("#### RERUN DBSCAN with optimal MINPTS ####")
####################################################
start.time <- Sys.time();print(start.time)

eps = mat$eps[mat$is.max][[1]] ; minPts = mat$minPts[mat$is.max][[1]]
print(paste0("Optimal minPts is ", minPts))
coords = lapply(data.list_split, function(df) {
  df$cluster <- dbscan::dbscan(df[c("x_um","y_um")], eps=eps, minPts=minPts, weights=df$nUMI)$cluster
  # collect QC metrics
  SB_total <- length(df$matched_beadbarcode)
  SB_UMI_total <- sum(df$nUMI)
  cell_noise <- df %>% filter(cluster == 0)
  SB_noise <- length(cell_noise$matched_beadbarcode)
  SB_UMI_noise <- sum(cell_noise$nUMI)
  cell_top_cluster <- df %>% filter(cluster == 1)
  SB_top_cluster <- length(cell_top_cluster$matched_beadbarcode)
  SB_UMI_top_cluster <- sum(cell_top_cluster$nUMI)
  m = max(df$cluster) ; umimax = max(df$nUMI)
  if (m >= 1) {
   df %<>% dplyr::filter(cluster==1)
   # xmu = weighted.mean(df$x_um,w=df$umi) ; ymu = weighted.mean(df$y_um,w=df$umi)
   xmu = matrixStats::weightedMedian(df$x_um,w=df$nUMI) ; ymu = matrixStats::weightedMedian(df$y_um,w=df$nUMI)
   # df %<>% mutate(wd=umi*((xmu-x_um)^2+(ymu-y_um)^2)) ; SE = sqrt(sum(df$wd)/sum(df$umi)/sum(df$umi))
   return(c(xmu, ymu, m, SB_total, SB_UMI_total, SB_noise, SB_UMI_noise, SB_top_cluster, SB_UMI_top_cluster, umimax))
  } else {
   return(c(0, 0, m, SB_total, SB_UMI_total, SB_noise, SB_UMI_noise, SB_top_cluster, SB_UMI_top_cluster, umimax))
  }
}) %>% do.call(rbind,.) %>% as.data.frame() %>% setNames(c("x_um","y_um","number_clusters","SB_total","SB_UMI_total","SB_noise","SB_UMI_noise","SB_top_cluster","SB_UMI_top_cluster","umimax")) %>%
  tibble::rownames_to_column(var = "cell_bc")

end.time <- Sys.time()
time.taken <- round(end.time - start.time, 2);print(time.taken)

##################################################
message("#### CLEANUP COORDINATES DATAFRAME ####")
##################################################
start.time <- Sys.time();print(start.time)
for (col in 2:ncol(coords)){
  coords[,col] <- as.numeric(coords[,col])
}

## create column with proportion SB noise and proportion SB UMI noise
coords <- coords %>%
  mutate(proportion_SB_noise = SB_noise / SB_total) %>%
  mutate(proportion_SB_UMI_noise = SB_UMI_noise / SB_UMI_total) %>%
  mutate(proportion_SB_top_cluster = SB_top_cluster / SB_total) %>%
  mutate(proportion_SB_UMI_top_cluster = SB_UMI_top_cluster / SB_UMI_total)

end.time <- Sys.time()
time.taken <- round(end.time - start.time, 2);print(time.taken)

##################################################
message("##### WRITE COORDINATES DATAFRAME #####")
################################################## 
write.table(coords, coords_output_path)

##################################################
message("###### CALCULATE QUALITY METRICS ######")
##################################################
start.time <- Sys.time();print(start.time)
## number cells mapped
spatially_mapped_top_cluster <- sum(coords$number_clusters == 1)
spatially_mapped_any_cluster_number <- sum(coords$number_clusters > 0)
proportion_cells_mapped <- (spatially_mapped_top_cluster/total_cells)[1]

## sb per cell
median_unique_SB_per_cell <- median(coords$SB_total)
mean_unique_SB_per_cell <- mean(coords$SB_total)
median_SB_UMI_per_cell <- median(coords$SB_UMI_total)
mean_SB_UMI_per_cell <- mean(coords$SB_UMI_total)

## signal to noise ratios total
median_proportion_unique_SB_top_cluster_total <- median(coords$proportion_SB_top_cluster)
mean_proportion_unique_SB_top_cluster_total <- mean(coords$proportion_SB_top_cluster)
median_proportion_SB_UMI_top_cluster_total <- median(coords$proportion_SB_UMI_top_cluster)
mean_proportion_SB_UMI_top_cluster_total <- mean(coords$proportion_SB_UMI_top_cluster)

## signal to noise ratios for mapped cells
median_mapped_cells_proportion_unique_SB_top_cluster <- (coords %>% filter(number_clusters == 1) %>%
                                                           select(proportion_SB_top_cluster) %>%
                                                           summarise(across(everything(), median)))$proportion_SB_top_cluster
mean_mapped_cells_proportion_unique_SB_top_cluster <- (coords %>% filter(number_clusters == 1) %>%
                                                         select(proportion_SB_top_cluster) %>%
                                                         summarise(across(everything(), mean)))$proportion_SB_top_cluster
median_mapped_cells_proportion_SB_UMI_top_cluster <- (coords %>% filter(number_clusters == 1) %>%
                                                        select(proportion_SB_UMI_top_cluster) %>%
                                                        summarise(across(everything(), median)))$proportion_SB_UMI_top_cluster
mean_mapped_cells_proportion_SB_UMI_top_cluster <- (coords %>% filter(number_clusters == 1) %>%
                                                      select(proportion_SB_UMI_top_cluster) %>%
                                                      summarise(across(everything(), mean)))$proportion_SB_UMI_top_cluster

nUMI_cutoff_combined=nUMI
summary_metrics <- data.frame(eps,
                              minPts,
                              nUMI_cutoff_combined,
                              spatially_mapped_top_cluster,
                              spatially_mapped_any_cluster_number,
                              total_cells,
                              proportion_cells_mapped,
                              median_unique_SB_per_cell,
                              mean_unique_SB_per_cell,
                              median_SB_UMI_per_cell,
                              mean_SB_UMI_per_cell,
                              median_proportion_unique_SB_top_cluster_total,
                              mean_proportion_unique_SB_top_cluster_total,
                              median_proportion_SB_UMI_top_cluster_total,
                              mean_proportion_SB_UMI_top_cluster_total,
                              median_mapped_cells_proportion_unique_SB_top_cluster,
                              mean_mapped_cells_proportion_unique_SB_top_cluster,
                              median_mapped_cells_proportion_SB_UMI_top_cluster,
                              mean_mapped_cells_proportion_SB_UMI_top_cluster
)

end.time <- Sys.time()
time.taken <- round(end.time - start.time, 2);print(time.taken)

######################################################
message("######### OUTPUT QUALITY METRICS ##########")
######################################################
write.csv(summary_metrics, file.path(general_plots_path,"summary_metrics.csv"))

######################################################
message("###### SB-UMI PLOTS FOR EACH NUCLEUS ######")
######################################################
start.time <- Sys.time();print(start.time)
N=50
mclapply(0:3, mc.cores=4, function(nc){
  message("Selecting nuclei with ", nc, " coordinates assigned.")
  cells_nc <- coords$cell_bc[coords$number_clusters == nc]
  n <- min(N, length(cells_nc))
  cell_bc_plots_path_nc_cluster <- file.path(cell_bc_plots_path, paste0("cells_", nc, "_coordinates_assigned"))
  dir.create(cell_bc_plots_path_nc_cluster)
  if (n>0){
    message(n, " nuclei with ", nc, " coordinates will be selected for plotting. Sampling in progress...")
    set.seed(123)
    cells_sampled <- sample(cells_nc, n, replace = FALSE)
    message(length(cells_sampled), " nuclei have been successfully sampled. Plotting in progress...")
    gen_NucleiPlot(cells_sampled, cell_bc_plots_path_nc_cluster,coords,cb_sb_spatial_data_filtered_by_total)
    }else{
      message("0 nucleus with ", nc, " coordinates assigned. Skip plotting.")
    }
  message("Done plotting for nuclei with ", nc, " coordinates assigned!")
})
end.time <- Sys.time()
time.taken <- round(end.time - start.time, 2);print(time.taken)

