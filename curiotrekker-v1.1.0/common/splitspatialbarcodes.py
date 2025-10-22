#!/usr/bin/env python

import pandas as pd
import sys
import os.path

print(sys.argv)
print(len(sys.argv))

if len(sys.argv) != 3:
    print("Please provide path to spatial barcode whitelist, outdir for splitted barcodes as arguments")
    sys.exit()
else:
    barcode_path=sys.argv[1]
    barcode_outdir=sys.argv[2]

whitelist=pd.read_csv(barcode_path, sep="\t", header=None)

#BARCODES
barcodes=whitelist.iloc[:,0]
barcodes_bybase=pd.DataFrame([list(x) for x in list(barcodes)])
barcodes_bybase.to_csv(os.path.join(barcode_outdir,"BeadBarcodes.txt"), header=None, index=None)

#BARCODE LOCATIONS
x=whitelist.iloc[:,1]
x=','.join([str(i) for i in x])
y=whitelist.iloc[:,2]
y=','.join([str(i) for i in y])

location_out = open(os.path.join(barcode_outdir,"BeadLocations.txt"), "w")
location_out.write(x+"\n")
location_out.write(y+"\n")
location_out.close()
