# Trekker Pipeline

## Overview:

The Trekker Bioinformatics Pipeline processes sequenced data from the Trekker Single-Cell Spatial Mapping Kit

**Average Cost:** 3 - 15 credits (dependent on data size) 

## Input:

1. Sample Name
2. Date of Analysis (YYYYMMDD)
3. Tile ID
4. Read 1 fastq.gz file
5. Read 2 fastq.gz file
6. Single Cell Directory (contains barcodes.tsv.gz, features.tsv.gz, matrix.mtx.gz)
7. Single Cell Platform:
> - TrekkerU_C = 10x Chromium Next GEM 3'v3.1
> - TrekkerU_CX = 10x Chromium GEM-X 3'v4
> - TrekkerU_R = BD Rhapsody WTA
8. Output Directory
9. Nuclei Subsampling:
> - <5 million nuclei = no
> - \>5 million nuclei = yes

## Description:

The Trekker pipeline extracts single nuclei barcodes from FASTQ Read 1 and spatial barcodes from FASTQ Read 2.
It also retrieves UMIs linked to each spatial barcode from Read 1.
After barcode matching, spatial positioning is done using the spatial barcodes associated with each single nucleus,
resulting in a spatial location assigned to each single nucleus.
The pipeline additionally conducts quality control to help determine the next steps.

## Learn more

For more information, visit the [Trekker Bioinformatics Pipeline Overview](https://knowledgebase.curiobioscience.com/bioinformatics/trekker-about-the-pipeline/)

## Support  
  
- **Latch Customer Support:** support@latch.bio
- **Takara Customer Support:** technical_support@takarabio.com
