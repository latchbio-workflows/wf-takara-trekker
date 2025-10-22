#!/bin/bash

set -e

#========================== Define Directory Paths ==========================
SCRIPT_DIR=/home/curiotrekker-v1.1.0/
OUT_DIR=/home/trekker_out/


#================ Check if samplesheet Argument is Provided =================
if [ "$#" -ne 1 ]; then
    echo "Abort the Pipeline. Error: Please provide samplesheet.csv"
    echo "Usage: bash $0 <samplesheet.csv>"
    exit 1
fi


#================ Check if samplesheet Exists & Extract Path ================
SAMPLESHEET="$1"
echo "Checking samplesheet..."
if [ ! -f "$SAMPLESHEET" ]; then
    echo "Error message:"
    echo "Abort the Pipeline. Error: File '$SAMPLESHEET' does not exist. Please provide a valid path to samplesheet".
    exit 1
else
    SAMPLESHEET_DIR=$(dirname "$SAMPLESHEET")
    echo "'$SAMPLESHEET' exists."
fi


#================= Function to Check if Input File Path Exists ===============
check_path() {
    local path="$1"
    local file_type="$2"
        if [[ ! -f "$path" ]]; then
	    echo "Error message:"
            echo "Abort the Pipeline. Error: File '$path' does not exist. Please check your samplesheet and provide a valid path to the '$file_type' value."
            exit 1
	else
	    echo " '$path' exists."
        fi
}


#========================= Function to Handle Errors ========================
error_msg() {
   FAILED_COMMAND="$BASH_COMMAND"
   LOG_FILE="${FAILED_COMMAND##*/}"
   STEP_NAME="${LOG_FILE%.log}"
   echo "Abort the Pipeline. Error: ${STEP_NAME} failed, Please refer to ${LOG_DIR}/${LOG_FILE} for details."
   exit 1
}


#=================== Set the trap to catch any ERR signal ===================
trap 'error_msg' ERR


#======================= Extract samplesheet Columns =======================
SAMPLE_DATA=$(tail -n +2 "$SAMPLESHEET" | head -n 1)
SAMPLE_ID=$(echo "$SAMPLE_DATA" | awk -F ',' '{print $1}')
SC_SAMPLE=$(echo "$SAMPLE_DATA" | awk -F ',' '{print $2}')
ANALYSIS_DATE=$(echo "$SAMPLE_DATA" | awk -F ',' '{print $3}')
TILE_ID_PATH=$(echo "$SAMPLE_DATA" | awk -F ',' '{print $4}')
TILE_ID="${TILE_ID_PATH##*/}" && TILE_ID="${TILE_ID%_*}"
FASTQ_CB=$(echo "$SAMPLE_DATA" | awk -F ',' '{print $5}')
FASTQ_TAGS=$(echo "$SAMPLE_DATA" | awk -F ',' '{print $6}')
SC_OUTDIR=$(echo "$SAMPLE_DATA" | awk -F ',' '{print $7}')
SC_OUTDIR_PATH="$(dirname "$SC_OUTDIR")"
SC_PLATFORM=$(echo "$SAMPLE_DATA" | awk -F ',' '{print $8}')
PROFILE="$(echo "$SAMPLE_DATA" | awk -F ',' '{print $9}' | sed 's/^ *//;s/ *$//')"
PROFILE_UPDATE=$(echo "$PROFILE" | tr '[:upper:]' '[:lower:]')
SUBSAMPLE="$(echo "$SAMPLE_DATA" | awk -F ',' '{print $10}' | sed 's/^ *//;s/ *$//')"
SUBSAMPLE_UPDATE=$(echo "$SUBSAMPLE" | tr '[:upper:]' '[:lower:]')
CORES=$(echo "$SAMPLE_DATA" | awk -F ',' '{print $11}')
LOG_DIR="$(mkdir -p "$SAMPLESHEET_DIR/log/$SAMPLE_ID" && echo "$SAMPLESHEET_DIR/log/$SAMPLE_ID")"


#======================= Initial Checks =======================
echo "Checking Trekker FASTQ R1..."
check_path "$FASTQ_CB" "fastq_1"
echo "Checking Trekker FASTQ R2..."
check_path "$FASTQ_TAGS" "fastq_2"
echo "Checking Trekker tile spatial barcode whitelist..."
check_path "$TILE_ID_PATH" "barcode_file"
echo "Checking nuclei subsampling option..."
if [[ "$SUBSAMPLE_UPDATE" == "yes" || "$SUBSAMPLE_UPDATE" == "no" ]]; then
	echo "Nuclei subsampling option is set to: $SUBSAMPLE_UPDATE"
else
	echo "Error message:"
	echo "Abort the Pipeline. Error: The 'subsample' value in the samplesheet must be yes or no (case insensitive). Please check your samplesheet and provide a valid value."
  exit 1  
fi
echo "Checking the number of cores requested..."
if [[ "$CORES" =~ ^[0-9]+$ ]]; then
	echo "Number of cores requested is set to: $CORES"
else
	echo "Error message:"
	echo "Abort the Pipeline. Error: The 'cores' value in the samplesheet must be an integer. Please check your samplesheet and provide a valid integer value."
  exit 1  
fi


#==================================  Run Trekker R or TrekkerU_R ==================================
if [[ "$SC_PLATFORM" == "TrekkerR" || "$SC_PLATFORM" == "TrekkerU_R" ]]; then
	if [ -d $SC_OUTDIR ]; then
		if [ -e $SC_OUTDIR/barcodes.tsv.gz ] && [ -e $SC_OUTDIR/features.tsv.gz ] && [ -e $SC_OUTDIR/matrix.mtx.gz ]; then
			echo "single-nuclei RNAseq outputs located. Starting Trekker Analysis using $PROFILE_UPDATE"
			if [[ "$PROFILE_UPDATE" == "singularity" ]]; then
				source "$SCRIPT_DIR/nuclei_locater_singularity.sh"
			elif [[ "$PROFILE_UPDATE" == "docker" ]]; then
				source "$SCRIPT_DIR/nuclei_locater_docker.sh"
			elif [[ "$PROFILE_UPDATE" == "conda" ]]; then
				source "$SCRIPT_DIR/nuclei_locater_conda.sh"	
			else
				echo "Error message:"
				echo "Abort the pipeline. Error: The 'profile' value in the samplesheet must be one of the following: singularity, docker, or conda. Please check your samplesheet and provide a valid value."
		        fi
		else
			echo "Error message:"
			echo "Abort the Pipeline. Error: Unable to locate single-nuclei RNAseq pipeline outputs. Please ensure barcodes.tsv.gz, features.tsv.gz and matrix.mtx.gz are in the folder specified by 'sc_outdir' in your samplesheet."
			exit 1
		fi
	else
		echo "Error message:"
		echo "Abort the Pipeline. Error: Unable to locate single-nuclei RNAseq pipeline output folder. Please ensure the path specified by 'sc_outdir' in your samplesheet exists."
		exit 1
	fi
#==================================  Run TrekkerC, TrekkerCX, TrekkerU_C, TrekkerU_CX ==================================
elif [[ "$SC_PLATFORM" == "TrekkerU_C" || "$SC_PLATFORM" == "TrekkerU_CX" || "$SC_PLATFORM" == "TrekkerC" || "$SC_PLATFORM" == "TrekkerCX" || "$SC_PLATFORM" == "TrekkerF" || "$SC_PLATFORM" == "TrekkerU_M" || "$SC_PLATFORM" == "TrekkerU_P" || "$SC_PLATFORM" == "TrekkerU_S" ]]; then	
	if [ -d $SC_OUTDIR ]; then
		if [ -e $SC_OUTDIR/barcodes.tsv.gz ] && [ -e $SC_OUTDIR/features.tsv.gz ] && [ -e $SC_OUTDIR/matrix.mtx.gz ]; then
			echo "single-nuclei RNAseq outputs located. Starting Trekker Analysis using $PROFILE_UPDATE"
			if [[ "$PROFILE_UPDATE" == "singularity" ]]; then
                                source "$SCRIPT_DIR/nuclei_locater_singularity.sh"
			elif [[ "$PROFILE_UPDATE" == "docker" ]]; then
				source "$SCRIPT_DIR/nuclei_locater_docker.sh"
			elif [[ "$PROFILE_UPDATE" == "conda" ]]; then
				source "$SCRIPT_DIR/nuclei_locater_conda.sh"
			else
				echo "Error message:"
				echo "Abort the pipeline. Error: The 'profile' value in the samplesheet must be one of the following: singularity, docker, or conda. Please check your samplesheet and provide a valid value."
			fi
		else 
			echo "Error message:"
			echo "Abort the Pipeline. Error: Unable to locate single-nuclei RNAseq pipeline outputs. Please ensure barcodes.tsv.gz, features.tsv.gz and matrix.mtx.gz are in the folder specified by 'sc_outdir' in your samplesheet."
			exit 1
		fi
	else
		echo "Error message:"
		echo "Abort the Pipeline. Error: Unable to locate single-nuclei RNAseq pipeline output folder. Please ensure the path specified by 'sc_outdir' in your samplesheet exists."
		exit 1
	fi
else
        echo "Error message:"
	echo "Abort the pipeline. Error: The 'sc_platform' value in the samplesheet must be one of the following: TrekkerU_C, TrekkerU_CX, TrekkerU_R, TrekkerC, TrekkerCX, or TrekkerR. Please check your samplesheet and provide a valid value."
fi

