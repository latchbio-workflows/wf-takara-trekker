#!bin/bash


DOCKER_CONTAINER=curiobioinformatics/curiotrekker:v1.1.0
PROFILE_CONDA_PATH=/opt/conda/envs/curio-trekker
TREKKEROUT_ROOT=${OUT_DIR}/${ANALYSIS_DATE}_${SAMPLE_ID}/
TREKKEROUT_SAMP=${TREKKEROUT_ROOT}/trekker_${SAMPLE_ID}/
TREKKEROUT_MAIN=${TREKKEROUT_SAMP}/output/
TREKKEROUT_MISC=${TREKKEROUT_SAMP}/misc/
TREKKEROUT_TILE=${TREKKEROUT_MISC}/${TILE_ID}/


mkdir -p ${TREKKEROUT_ROOT}
mkdir -p ${TREKKEROUT_SAMP}
mkdir -p ${TREKKEROUT_MAIN}
mkdir -p ${TREKKEROUT_MISC}
mkdir -p ${TREKKEROUT_TILE}


echo "Start fastq_parser"
docker run -v ${SCRIPT_DIR}:${SCRIPT_DIR} -v ${FASTQ_CB}:${FASTQ_CB} -v ${FASTQ_TAGS}:${FASTQ_TAGS} -v ${SC_OUTDIR}:${SC_OUTDIR} -v ${TREKKEROUT_MISC}:${TREKKEROUT_MISC} ${DOCKER_CONTAINER} python ${SCRIPT_DIR}/common/fastq_parser.py \
	${SAMPLE_ID} \
	${FASTQ_CB} \
        ${FASTQ_TAGS} \
	${SC_OUTDIR} \
	${SCRIPT_DIR}/cellbarcode_whitelists/ \
	${SC_PLATFORM} \
	${TREKKEROUT_MISC} >& \
        ${LOG_DIR}/fastq_parser.log
echo "fastq_parser Done"


echo "Start splitspatialbarcodes"
docker run -v ${SCRIPT_DIR}:${SCRIPT_DIR} -v ${TILE_ID_PATH}:${TILE_ID_PATH} -v ${TREKKEROUT_MISC}:${TREKKEROUT_MISC} ${DOCKER_CONTAINER} python ${SCRIPT_DIR}/common/splitspatialbarcodes.py \
	${TILE_ID_PATH} \
	${TREKKEROUT_TILE} >& \
	${LOG_DIR}/beadbarcode_splitter.log
echo "splitspatialbarcodes Done"


echo "Start bead_matching"
docker run -v ${SCRIPT_DIR}:${SCRIPT_DIR} -v ${TREKKEROUT_MISC}:${TREKKEROUT_MISC} ${DOCKER_CONTAINER} python ${SCRIPT_DIR}/common/bead_matching.py \
	-b ${TREKKEROUT_MISC}/reads_per_SB_${SAMPLE_ID}.txt \
	-i ${TILE_ID} \
	-d ${TREKKEROUT_MISC} \
	-o ${TREKKEROUT_MISC}/matching_result_${SAMPLE_ID}.csv >& \
	${LOG_DIR}/bead_matching.log
echo "bead_matching Done"


echo "Start spatial"
docker run -v ${SCRIPT_DIR}:${SCRIPT_DIR} -v ${TREKKEROUT_MISC}:${TREKKEROUT_MISC} -v ${TREKKEROUT_MAIN}:${TREKKEROUT_MAIN} ${DOCKER_CONTAINER} Rscript --vanilla ${SCRIPT_DIR}/common/spatial.R \
	${SAMPLE_ID} \
	${TREKKEROUT_MISC} \
	${TREKKEROUT_MAIN} \
	${SC_PLATFORM} \
	${SUBSAMPLE_UPDATE} \
	${CORES} >& \
	${LOG_DIR}/spatial.log
echo "spatial Done"


echo "Start analysis"
docker run -v ${SCRIPT_DIR}:${SCRIPT_DIR} -v ${SC_OUTDIR}:${SC_OUTDIR} -v ${TREKKEROUT_MISC}:${TREKKEROUT_MISC} -v ${TREKKEROUT_MAIN}:${TREKKEROUT_MAIN} ${DOCKER_CONTAINER} Rscript --vanilla ${SCRIPT_DIR}/common/analysis.R \
	${SAMPLE_ID} \
	${SC_PLATFORM} \
	${SCRIPT_DIR} \
	${SC_OUTDIR} \
	${TREKKEROUT_MISC} \
	${TREKKEROUT_MAIN} \
	${PROFILE_CONDA_PATH} >& \
	${LOG_DIR}/analysis.log
echo "analysis Done"


echo "Start mismatch_analysis"
docker run -v ${SCRIPT_DIR}:${SCRIPT_DIR} -v ${TREKKEROUT_MISC}:${TREKKEROUT_MISC} ${DOCKER_CONTAINER} python ${SCRIPT_DIR}/common/extended_qc/mismatch_analysis.py \
	${SAMPLE_ID} \
	${TREKKEROUT_MISC} >& \
	${LOG_DIR}/mismatch_analysis.log
echo "mismatch_analysis Done"


echo "Start genmetrics"
docker run -v ${SCRIPT_DIR}:${SCRIPT_DIR} -v ${LOG_DIR}:${LOG_DIR} -v ${TREKKEROUT_MISC}:${TREKKEROUT_MISC} -v ${TREKKEROUT_MAIN}:${TREKKEROUT_MAIN} ${DOCKER_CONTAINER} python ${SCRIPT_DIR}/common/genmetrics.py \
	${SAMPLE_ID} \
	${TILE_ID} \
	${SC_PLATFORM} \
	${LOG_DIR} \
	${TREKKEROUT_MISC} \
	${TREKKEROUT_MAIN} >& \
	${LOG_DIR}/genmetrics.log
echo "genmetrics Done"


echo "Start genreport"
docker run -v ${SCRIPT_DIR}:${SCRIPT_DIR} -v ${TREKKEROUT_MISC}:${TREKKEROUT_MISC} -v ${TREKKEROUT_MAIN}:${TREKKEROUT_MAIN} ${DOCKER_CONTAINER} Rscript --vanilla ${SCRIPT_DIR}/common/genreport.R \
	${SAMPLE_ID} \
	${TILE_ID} \
	${SCRIPT_DIR}/common/htmlrender.Rmd \
	${TREKKEROUT_MAIN} \
	${SC_PLATFORM} \
	${TREKKEROUT_MAIN}/${SAMPLE_ID}_summary_metrics.csv \
	${TREKKEROUT_MAIN}/${SAMPLE_ID}_variable_features_clusters.csv \
	${TREKKEROUT_MAIN}/${SAMPLE_ID}_variable_features_spatial_moransi.txt \
	${TREKKEROUT_MAIN}/intermediates/${SAMPLE_ID}_seurat_spatial.rds \
	${TREKKEROUT_MAIN}/intermediates/${SAMPLE_ID}_Positioned_seurat_spatial.rds \
	${TREKKEROUT_MISC}/${SAMPLE_ID}_mismatchfreq.csv >& \
	${LOG_DIR}/genreport.log
echo "genreport Done"
