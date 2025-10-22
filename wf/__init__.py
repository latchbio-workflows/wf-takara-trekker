"""
Trekker Pipeline
"""

# from enum import Enum

from latch.resources.launch_plan import LaunchPlan
from latch.resources.workflow import workflow
from latch.types.directory import LatchDir, LatchOutputDir
from latch.types.file import LatchFile
from latch.types.metadata import (
    LatchAuthor,
    LatchMetadata,
    LatchParameter,
    LatchRule,
    Params,
    Section,
    Text,
)
from wf.trekker_wf import *

flow = [
    Section(
        "Trekker Parameters",
        Params(
            "sample_id",
            "sc_sample",
            "analysis_date",
            "tile_id",
            "fastq_cb",
            "fastq_tags",
            "sc_outdir",
        ),
        Params("sc_platform"),
        Text("- TrekkerU_C = 10x Chromium Next GEM 3'v3.1"),
        Text("- TrekkerU_CX = 10x Chromium GEM-X 3'v4"),
        Text("- TrekkerU_R = BD Rhapsody WTA"),
        Text(""),
        Params("subsample_update"),
        Text("- <5 million nuclei: no"),
        Text("- \>5 million nuclei: yes"),
        Text(""),
        Params("cores", "output_dir"),
    ),
]

metadata = LatchMetadata(
    display_name="Trekker Pipeline",
    documentation="tbd.dev",
    author=LatchAuthor(
        name="Takara",
        email="alecks_kutchma@takarabio.com",
        github="github.com/curio-bioinformatics/latch_platform.git",
    ),
    repository="https://github.com/curio-bioinformatics/latch.git",
    license="MIT",
    parameters={
        "sample_id": LatchParameter(
            display_name="Sample Name",
            description="Name of the experimental sample.",
            batch_table_column=True,  # Show this parameter in batched mode.
            rules=[
                LatchRule(
                    regex="(^\S*$)$",
                    message="Strings without spaces are valid",
                )
            ],
        ),
        "analysis_date": LatchParameter(
            display_name="Date of Analysis (YYYYMMDD, i.e. 20240101)",
            description="The date of analysis (strings containing 8 digits are valid)",
            batch_table_column=True,
            rules=[
                LatchRule(
                    regex="^\d{8}$",
                    message="strings containing 8 digits are valid",
                )
            ],
        ),
        "tile_id": LatchParameter(
            display_name="Tile ID (i.e. LTTag0053_003)",
            description="ID of the Trekker tile.",
            batch_table_column=True,
            rules=[
                LatchRule(
                    regex="^\S*$",
                    message="Strings without spaces are valid",
                )
            ],
        ),
        "fastq_cb": LatchParameter(
            display_name="Read 1 fastq.gz file",
            description="Paired-end read 1 file to be assembled.",
            batch_table_column=True,
            rules=[
                LatchRule(
                    regex="(.fastq.gz|.fq.gz)$",
                    message="Only fastq.gz or fq.gz extensions are valid",
                )
            ],
        ),
        "fastq_tags": LatchParameter(
            display_name="Read 2 fastq.gz file",
            description="Paired-end read 2 file to be assembled.",
            batch_table_column=True,  # Show this parameter in batched mode.
            rules=[
                LatchRule(
                    regex="(.fastq.gz|.fq.gz)$",
                    message="Only fastq.gz or fq.gz extensions are valid",
                )
            ],
        ),
        "sc_outdir": LatchParameter(
            display_name="Single Cell Directory",
            description="Directory containing single cell files (barcodes.tsv.gz, features.tsv.gz, matrix.mtx.gz).",
            batch_table_column=True,
        ),
        "sc_platform": LatchParameter(
            display_name="Single Cell Platform",
            description="Type of the single cell platform.",
            batch_table_column=True,
        ),
        "output_dir": LatchParameter(
            display_name="Output Directory",
            description="Directory where the output files will be stored.",
            batch_table_column=True,
            rules=[
                LatchRule(
                    regex="^\S*$",
                    message="Strings without spaces are valid",
                )
            ],
        ),
        "subsample_update": LatchParameter(
            display_name="Nuclei Subsampling",
            description="Conduct subsampling of the nuclei",
            batch_table_column=True,
        ),
    },
    tags=[],
    flow=flow,
)


@workflow(metadata)
def trekker_pipeline_wf(
    sample_id: str,
    analysis_date: str,
    tile_id: str,
    fastq_cb: LatchFile,
    fastq_tags: LatchFile,
    sc_outdir: LatchDir,
    sc_platform: Platform,
    output_dir: LatchOutputDir,
    subsample_update: Subsample = Subsample.no,
):
    """Trekker Pipeline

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
    """
    # new_variable = parameter_name
    return Task(
        sample_id=sample_id,
        analysis_date=analysis_date,
        tile_id=tile_id,
        fastq_cb=fastq_cb,
        fastq_tags=fastq_tags,
        sc_outdir=sc_outdir,
        sc_platform=sc_platform,
        output_dir=output_dir,
        subsample_update=subsample_update,
    )


"""
Add test data with a LaunchPlan. Provide default values in a dictionary with
the parameter names as the keys. These default values will be available under
the 'Test Data' dropdown at console.latch.bio.
"""
LaunchPlan(
    trekker_pipeline_wf,
    "TrekkerU_C Test Data",
    {
        "sample_id": str("TrekkerU_C_MouseBrain"),
        "analysis_date": str("20240916"),
        "tile_id": str("LTTag0053_003"),
        "fastq_cb": LatchFile(
            "s3://latch-public/test-data/35729/trekker_test/TrekkerU_C_Mouse_brain_R1_001.fastq.gz"
        ),
        "fastq_tags": LatchFile(
            "s3://latch-public/test-data/35729/trekker_test/TrekkerU_C_Mouse_brain_R2_001.fastq.gz"
        ),
        "sc_outdir": LatchDir(
            "s3://latch-public/test-data/35729/trekker_test/scRNAseq/"
        ),
        "sc_platform": Platform("TrekkerU_C"),
        "subsample_update": Subsample("no"),
    },
)
