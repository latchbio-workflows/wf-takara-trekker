import pandas as pd
import os
import sys

def hamming_distance(chaine1, chaine2):
    return sum(c1 != c2 for c1, c2 in zip(chaine1, chaine2))

def find_mismatch(chaine1, chaine2):
    return [i for i in range(len(chaine1)) if chaine1[i] != chaine2[i]]

def increment_mismatch_reads(chaine1, chaine2, nreads):
    list_mismatches = [0]*14
    pos = find_mismatch(chaine1, chaine2)
    target = [nreads]*len(pos)
    for x,y in zip(pos, target):
        list_mismatches[x]=y
    return list_mismatches

print(sys.argv)
print(len(sys.argv))

if len(sys.argv) != 3:
    print("Please provide sample id and path to misc folder as arguments")
    sys.exit()
else:
    sample_id = sys.argv[1]
    dir_misc = sys.argv[2]

bcmatching_results = pd.read_csv(os.path.join(dir_misc,"matching_result_"+sample_id+".csv"), index_col=0)
sequenced_barcodes = pd.read_csv(os.path.join(dir_misc,"reads_per_SB_"+sample_id+".txt"), index_col=0)
sequenced_barcodes.columns = ["num_reads"]


bcmatching_results = bcmatching_results.join(sequenced_barcodes)
bcmatching_results["illumina_barcodes"] = bcmatching_results.index

total_reads = bcmatching_results["num_reads"].sum()
print("Total useful reads based on SB")
print(total_reads)

# calculate the number of reads that have a mismatch at each spatial barcode location
bcmatching_results["mismatches"] = bcmatching_results.apply(lambda x: increment_mismatch_reads(x.illumina_barcodes, x.matched_beadbarcode, x.num_reads), axis=1)
pd_mismatches = pd.DataFrame(bcmatching_results["mismatches"].tolist())
print(pd_mismatches)

list_mismatches = round(100*pd_mismatches.sum()/total_reads,2)

list_mismatches.to_csv(os.path.join(dir_misc, sample_id+"_mismatchfreq.csv"), index=None)

#useful reads per nucei
nucleimatching_results = pd.read_csv(os.path.join(dir_misc, sample_id+"_reads_perMatchedCB_SB.txt"), sep=",")
nucleimatching_results.set_index(nucleimatching_results.columns[2], inplace=True)

nucleimatching_results = nucleimatching_results.join(bcmatching_results["matched_beadbarcode"], how="inner")
print(nucleimatching_results.head())
print("Done")

df_useful_reads_perNuclei = nucleimatching_results.groupby(nucleimatching_results.columns[1])[nucleimatching_results.columns[0]].sum()
#print(df_useful_reads_perNuclei)

print("Total useful reads based on CB")
print(df_useful_reads_perNuclei.sum())

Median_useful_reads_per_nuclei = round(df_useful_reads_perNuclei.median(),0)
Mean_useful_reads_per_nuclei = round(df_useful_reads_perNuclei.mean(),0)

summary_reads = pd.DataFrame({'proper_reads_matched_to_seeker_whitelist': [total_reads],
                              'Median_useful_reads_per_nuclei': [Median_useful_reads_per_nuclei],
                              'Mean_useful_reads_per_nuclei': [Mean_useful_reads_per_nuclei]})
print(summary_reads)

summary_reads.to_csv(os.path.join(dir_misc, sample_id+"_properreads_matched_to_seeker_whitelist.csv"))

