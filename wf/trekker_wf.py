import os
import subprocess
from enum import Enum
from latch.resources.tasks import custom_task
from latch.types.directory import LatchDir, LatchOutputDir
from latch.types.file import LatchFile


class Subsample(Enum):
    yes = "yes"
    no = "no"


class Platform(Enum):
    TrekkerU_C = "TrekkerU_C"
    TrekkerU_CX = "TrekkerU_CX"
    TrekkerU_R = "TrekkerU_R"


def allocate_memory(
    fastq_cb: LatchFile, fastq_tags: LatchFile, **kwargs
) -> int:  # GiBs of storage to allocate
    try:
        fastq_cb_size = fastq_cb.size() / 1024**3
        fastq_tags_size = fastq_tags.size() / 1024**3
        if fastq_cb_size > 9 or fastq_tags_size > 9:
            return 954
        return 256
    except ValueError:
        ### handling the case where files are in an s3 bucket
        return 256


@custom_task(cpu=16, memory=allocate_memory)
def Task(
    sample_id: str,
    analysis_date: str,
    tile_id: str,
    fastq_cb: LatchFile,
    fastq_tags: LatchFile,
    sc_outdir: LatchDir,
    sc_platform: Platform,
    output_dir: LatchOutputDir,
    subsample_update: Subsample = Subsample.no,
) -> LatchOutputDir:
    sc_output_local_dir = sc_outdir.local_path
    os.makedirs(sc_output_local_dir, exist_ok=True)
    out_dir = f"/root/{analysis_date}_{sample_id}"
    tile_barcodes = f"s3://ab-everest-images/{tile_id}_BeadBarcodes.txt"

    cmd_download_bead_barcodes = [
        "aws",
        "s3",
        "cp",
        tile_barcodes,
        ".",
        "--no-sign-request",
    ]
    print(" ".join(cmd_download_bead_barcodes))
    subprocess.run(" ".join(cmd_download_bead_barcodes), shell=True)

    cmd = [
        "bash",
        "wf/nucleai_locater_conda.sh",
        sample_id,
        analysis_date,
        tile_id,
        fastq_cb.local_path,
        fastq_tags.local_path,
        sc_output_local_dir,
        subsample_update.value,
        "16",
        f"{tile_id}_BeadBarcodes.txt",
        sc_platform.value,
    ]

    print(" ".join(cmd))
    subprocess.run(" ".join(cmd), shell=True)
    print(os.listdir(out_dir))
    return LatchOutputDir(
        out_dir, f"{output_dir.remote_path}/{analysis_date}_{sample_id}"
    )
