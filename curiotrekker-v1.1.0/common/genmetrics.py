#!/usr/bin/env python

import pandas as pd
import sys
import os
import numpy as np

def log(msg):
    print(msg)

def extract_info(summary, key_word, next_row, info_index):
    keyword_row_index = summary.index[summary[0].str.contains(key_word)]
    info_row_index = keyword_row_index[0]+next_row
    info_row = summary.iloc[info_row_index][0]
    info_split = info_row.strip().split(" ")
    info = int(info_split[info_index])
    return info

def create_df(name_lst, value_list):
    df = pd.DataFrame(list(zip(name_lst, value_list)),
               columns =['Metrics', 'Value'])
    return df

print(sys.argv)
print(len(sys.argv))

if len(sys.argv) != 7:
    print("Please provide sample id, tile id, single cell platform, log dir, misc dir, output dir as arguments")
    sys.exit()
else:
    sample_id = sys.argv[1]
    tile_id = sys.argv[2] 
    scRNAseq_assay = sys.argv[3]
    logdir = sys.argv[4]
    trekkerout_misc = sys.argv[5]
    trekkerout_main = sys.argv[6]

path_nuclei_bc_match_summary = os.path.join(trekkerout_misc, "matcher_summary_"+sample_id+".txt") 
path_seeker_bc_match_summary = os.path.join(logdir, "bead_matching.log")
path_spatial_positioning_summary = os.path.join(trekkerout_main, "plots", "summary_metrics.csv") 
path_seeker_bc_read_match_summary = os.path.join(trekkerout_misc, sample_id+"_properreads_matched_to_seeker_whitelist.csv")
path_position_confidence_summary = os.path.join(trekkerout_misc, sample_id+"_summary_position_conf_consolidated.txt")

spatial_positioning_summary = pd.read_csv(path_spatial_positioning_summary, sep=",", index_col=0)
seeker_bc_match_summary = pd.read_csv(path_seeker_bc_match_summary, sep="\t", header=None)
nuclei_bc_match_summary = pd.read_csv(path_nuclei_bc_match_summary, sep=",")
seeker_bc_read_match_summary = pd.read_csv(path_seeker_bc_read_match_summary, sep=",")
position_confidence_summary = pd.read_csv(path_position_confidence_summary, sep="\t")

#df_PARAMETERS
log("df_PARAMETERS")
name_lst = [
        "eps",
        "Min_spatial_barcodes_used_to_locate_a_nucleus_centroid",
        "Maximum_UMI_cutoff"
        ]

value_list = [
        '%.0f'%(spatial_positioning_summary.iloc[0]["eps"]),
        '%.0f'%(spatial_positioning_summary.iloc[0]["minPts"]),
        '%.0f'%(spatial_positioning_summary.iloc[0]["nUMI_cutoff_combined"])
        ]

df_PARAMETERS = create_df(name_lst, value_list)
print(df_PARAMETERS.shape)

#df_METADATA
log("df_METADATA")
name_lst = [
        "Sample_ID",
        "Single_cell_assay",
        "Tile_ID"
        ]

value_list=[
        sample_id,
        scRNAseq_assay,
        tile_id
        ]

df_METADATA = create_df(name_lst, value_list)
print(df_METADATA.shape)

#df_NUCLEI_RECOVERY_QC
log("df_NUCLEI_RECOVERY_QC")
Total_nuclei_from_WTA_library = nuclei_bc_match_summary.iloc[0]["cb_snRNAseq"]
Total_nuclei_from_WTA_library_found_in_tags_library = nuclei_bc_match_summary.iloc[0]["cb_matched"]
Pct_nuclei_from_WTA_library_found_in_tags_library = 100*Total_nuclei_from_WTA_library_found_in_tags_library/Total_nuclei_from_WTA_library

name_lst = [
        "Total_nuclei_from_single-nuclei_sequencing_library",
        "Nuclei_from_single-nuclei_sequencing_library_found_in_Trekker_library",
        "Pct_nuclei_in_Trekker_library",
        "Nuclei_from_single-nuclei_sequencing_library_found_in_Trekker_library_with_valid_spatial_barcodes",
        "Pct_nuclei_in_Trekker_library_with_valid_spatial_barcodes",
        "Total_nuclei_positioned",
        "Pct_nuclei_positioned",
        "Total_nuclei_positioned_with_1_spatial_location",
        "Pct_nuclei_positioned_with_1_spatial_location",
        "Pct_nuclei_positioned_with_2+_spatial_locations"
        ]

value_list = [
        '%.0f'%(Total_nuclei_from_WTA_library),
        '%.0f'%(Total_nuclei_from_WTA_library_found_in_tags_library),
        '%.2f'%(Pct_nuclei_from_WTA_library_found_in_tags_library), 
        '%.0f'%(spatial_positioning_summary.iloc[0]["total_cells"]),
        '%.2f'%(100*spatial_positioning_summary.iloc[0]["total_cells"]/Total_nuclei_from_WTA_library),
        '%.0f'%(spatial_positioning_summary.iloc[0]['spatially_mapped_any_cluster_number']),
        '%.2f'%(100*spatial_positioning_summary.iloc[0]['spatially_mapped_any_cluster_number']/Total_nuclei_from_WTA_library),
        '%.0f'%(spatial_positioning_summary.iloc[0]['spatially_mapped_top_cluster']),
        '%.2f'%(100*spatial_positioning_summary.iloc[0]['spatially_mapped_top_cluster']/Total_nuclei_from_WTA_library),
        '%.2f'%(100*((spatial_positioning_summary.iloc[0]['spatially_mapped_any_cluster_number']-spatial_positioning_summary.iloc[0]['spatially_mapped_top_cluster'])/Total_nuclei_from_WTA_library))
        ]

df_NUCLEI_RECOVERY_QC = create_df(name_lst, value_list)
print(df_NUCLEI_RECOVERY_QC.shape)

#df_READ_RECOVERY_QC_PART1
log("df_READ_RECOVERY_QC_PART1")

Total_readpairs_in_tags_library = nuclei_bc_match_summary.iloc[0]["Total_reads"]
Readpairs_with_exact_UP = nuclei_bc_match_summary.iloc[0]["UP_site_matches"]
Pct_readpairs_with_exact_UP = 100*Readpairs_with_exact_UP/Total_readpairs_in_tags_library

name_lst = [
        "Total_readpairs_in_Trekker_library",
        "Readpairs_with_proper_structure",
        "Pct_readpairs_with_proper_structure"
        ]

value_list = [
        '%.0f'%(Total_readpairs_in_tags_library),
        '%.0f'%(Readpairs_with_exact_UP),
        '%.2f'%(Pct_readpairs_with_exact_UP) 
        ]

df_READ_RECOVERY_QC_PART1 = create_df(name_lst, value_list)
print(df_READ_RECOVERY_QC_PART1.shape)

#df_READ_RECOVERY_QC_PART2
log("df_READ_RECOVERY_QC_PART2")
nuclei_bc_match_summary = pd.read_csv(path_nuclei_bc_match_summary, sep=",")
Readpairs_matched_to_WTA_nuclei_barcodes = nuclei_bc_match_summary.iloc[0]["cb_matched_reads"]
Fraction_properstructure_readpairs_matched_to_WTA_nuclei_barcodes = Readpairs_matched_to_WTA_nuclei_barcodes/nuclei_bc_match_summary.iloc[0]["UP_site_matches"]
Pct_readpairs_matched_to_WTA_nuclei_barcodes = Pct_readpairs_with_exact_UP*Fraction_properstructure_readpairs_matched_to_WTA_nuclei_barcodes
Pct_readpairs_matched_to_WTA_nuclei_barcodes_and_seeker_whitelist = 100*seeker_bc_read_match_summary.iloc[0]['proper_reads_matched_to_seeker_whitelist']/Readpairs_matched_to_WTA_nuclei_barcodes
Pct_useful_reads = Pct_readpairs_matched_to_WTA_nuclei_barcodes*Pct_readpairs_matched_to_WTA_nuclei_barcodes_and_seeker_whitelist/100

name_lst = [
        "Readpairs_used_for_matching_to_single_nuclei_barcodes",
        "Readpairs_matched_single_nuclei_barcodes",
        "Pct_readpairs_matched_to_single_nuclei_barcodes",
        "Readpairs_matched_to_single_nuclei_barcodes_with_valid_spatial_barcodes",
        "Pct_readpairs_matched_to_single_nuclei_barcodes_with_valid_spatial_barcodes",
        "Pct_useful_reads"
        ]

value_list = [
        '%.0f'%(nuclei_bc_match_summary.iloc[0]["UP_site_matches"]),
        '%.0f'%(Readpairs_matched_to_WTA_nuclei_barcodes),
        '%.2f'%(Pct_readpairs_matched_to_WTA_nuclei_barcodes),
        '%.0f'%(seeker_bc_read_match_summary.iloc[0]['proper_reads_matched_to_seeker_whitelist']),
        '%.2f'%(Pct_readpairs_matched_to_WTA_nuclei_barcodes_and_seeker_whitelist),
        '%.2f'%(Pct_useful_reads)
        ]

df_READ_RECOVERY_QC_PART2 = create_df(name_lst, value_list)
print(df_READ_RECOVERY_QC_PART2.shape)

#df_BARCODE_MATCHING_QC
log("df_BARCODE_MATCHING_QC")

Total_seqenced_spatial_barcodes_in_tags_data = extract_info(seeker_bc_match_summary, "Number of barcode from Illumina reads", 0, -1)
Total_seqenced_spatial_barcodes_perfectly_matched_to_whitelist = extract_info(seeker_bc_match_summary, "exact match", 0, -1)
Total_seqenced_spatial_barcodes_approximately_matched_to_whitelist = extract_info(seeker_bc_match_summary, "fuzzy match", 0, -1)

name_lst = [
        "Total_sequenced_spatial_barcodes", 
        "Sequenced_spatial_barcodes_perfectly_matched_to_whitelist", 
        "Sequenced_spatial_barcodes_approximately_matched_to_whitelist",
        "Pct_valid_spatial_barcodes"
        ]

value_list = [
        '%.0f'%(Total_seqenced_spatial_barcodes_in_tags_data),
        '%.0f'%(Total_seqenced_spatial_barcodes_perfectly_matched_to_whitelist),
        '%.0f'%(Total_seqenced_spatial_barcodes_approximately_matched_to_whitelist),
        '%.2f'%(100*(Total_seqenced_spatial_barcodes_perfectly_matched_to_whitelist+Total_seqenced_spatial_barcodes_approximately_matched_to_whitelist)/Total_seqenced_spatial_barcodes_in_tags_data)
        ]

df_BARCODE_MATCHING_QC = create_df(name_lst, value_list)
print(df_BARCODE_MATCHING_QC.shape)

## df_DEPTH
log("df_DEPTH")

name_lst = [
        "Median_spatial_barcodes_per_nuclei",
        "Mean_spatial_barcodes_per_nuclei",
        "Median_spatial_barcodes_UMI_per_nuclei",
        "Mean_spatial_barcodes_UMI_per_nuclei",
        "Median_reads_per_nuclei",
        "Mean_reads_per_nuclei",
        "Median_useful_reads_per_nuclei",
        "Mean_useful_reads_per_nuclei"
        ]
value_list = [
        '%.0f'%(spatial_positioning_summary.iloc[0]["median_unique_SB_per_cell"]),
        '%.0f'%(spatial_positioning_summary.iloc[0]["mean_unique_SB_per_cell"]),
        '%.0f'%(spatial_positioning_summary.iloc[0]["median_SB_UMI_per_cell"]),
        '%.0f'%(spatial_positioning_summary.iloc[0]["mean_SB_UMI_per_cell"]),
        '%.0f'%(nuclei_bc_match_summary.iloc[0]["Median_reads_per_nuclei"]),
        '%.0f'%(nuclei_bc_match_summary.iloc[0]["Mean_reads_per_nuclei"]),
        '%.0f'%(seeker_bc_read_match_summary.iloc[0]['Median_useful_reads_per_nuclei']),
        '%.0f'%(seeker_bc_read_match_summary.iloc[0]['Mean_useful_reads_per_nuclei'])
        ]

df_DEPTH = create_df(name_lst, value_list)
print(df_DEPTH.shape)

## df_SIGNAL_VS_NOISE
log("df_SIGNAL_VS_NOISE")
name_lst = [
        "median_proportion_unique_SB_top_cluster_total",
        "mean_proportion_unique_SB_top_cluster_total",
        "median_proportion_SB_UMI_top_cluster_total",
        "mean_proportion_SB_UMI_top_cluster_total",
        "median_mapped_cells_proportion_unique_SB_top_cluster",
        "mean_mapped_cells_proportion_unique_SB_top_cluster",
        "median_mapped_cells_proportion_SB_UMI_top_cluster",
        "mean_mapped_cells_proportion_SB_UMI_top_cluster"
        ]

value_list = ['%.4f'% m for m in spatial_positioning_summary.iloc[0][name_lst]]
name_lst = [m.capitalize() for m in name_lst]
df_SIGNAL_VS_NOISE = create_df(name_lst, value_list)
print(df_SIGNAL_VS_NOISE.shape)

## df_position_confidence_summary
log("df_position_confidence_summary")

name_lst = list(position_confidence_summary.columns)
value_list = ['%.0f'% m for m in position_confidence_summary.iloc[0][name_lst]]
name_lst = ["Nuclei_" + s for s in list(position_confidence_summary.columns)]
df_position_confidence_summary = create_df(name_lst, value_list)
print(df_position_confidence_summary.shape)

## df_pct_position_confidence_summary
pct_position_confidence_summary = position_confidence_summary.div(int(position_confidence_summary.sum(axis=1).iloc[0]))*100
name_lst = ["pct_" + s for s in list(pct_position_confidence_summary.columns)]
value_list = ['%.2f'% m for m in list(pct_position_confidence_summary.iloc[0])]
df_pct_position_confidence_summary = create_df(name_lst, value_list)
print(df_pct_position_confidence_summary.shape)

#Concatenation

log("Concatenating all metrics")
df_vertical_concat = pd.concat([df_METADATA,
                                df_PARAMETERS, 
                                df_NUCLEI_RECOVERY_QC,
                                df_READ_RECOVERY_QC_PART1,
                                df_READ_RECOVERY_QC_PART2,
                                df_BARCODE_MATCHING_QC,
                                df_DEPTH,
                                df_SIGNAL_VS_NOISE,
                                df_position_confidence_summary,
                                df_pct_position_confidence_summary], axis=0)

print(df_vertical_concat.shape)
df_vertical_concat.set_index('Metrics', inplace=True)

log("Output compiled metrics")
df_vertical_concat.to_csv(os.path.join(trekkerout_main, sample_id+"_summary_metrics.csv"), index=True, header=True)

