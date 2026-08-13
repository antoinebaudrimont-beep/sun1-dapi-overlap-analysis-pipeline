# SUN-1–DAPI overlap analysis

This project segments paired SUN-1 and DAPI fluorescence images with Cellpose 4, measures the overlap of each retained SUN-1 object with the DAPI mask, and exports per-object overlap and shape measurements for downstream analysis.

![Workflow overview](sun1_dapi_overlap_pipeline_overview.png)

## Workflow

1. Manually select the region of interest corresponding to the first ten germ-cell rows after meiotic entry.
2. Split the DAPI and SUN-1 fluorescence channels and save them as separate TIFF images.
3. Segment each channel independently with the Cellpose 4 super-generalist model, using channel-specific parameters that remain constant across samples.
4. Match each SUN-1 segmentation with its corresponding DAPI segmentation.
5. Exclude SUN-1 objects with no DAPI overlap or an overlap area smaller than 30% of the mean SUN-1 object area in that image.
6. Measure SUN-1 area, DAPI-overlapping area, overlap fraction, and shape descriptors.
7. Export the measurements to CSV for downstream statistical analysis and visualization, for example in GraphPad Prism.

The Python script implements steps 3–6 and the CSV export in step 7. ROI selection, channel splitting, downstream gating, statistical testing, and plotting are not performed by the script.

## Files

- `sun1_dapi_cellpose_overlap_analysis.py`: segmentation and measurement script
- `sun1_dapi_overlap_pipeline_overview.png`: flattened workflow figure exported from the original Photoshop document
- `README.md`: workflow and usage documentation

## Input preparation and naming

Place the single-channel DAPI and SUN-1 images in one input directory. Supported filename extensions are lowercase `.tif`, `.png`, and `.jpg`.

The pairing logic requires the two files in a pair to have identical names except for the lowercase channel token `sun1` or `dapi`. For example:

```text
wildtype_01_sun1.tif
wildtype_01_dapi.tif
```

The genotype is taken from the portion of the SUN-1 filename before the first underscore. In the example above, the recorded genotype is `wildtype`.

Any input filename that does not contain `dapi` (case-insensitive) is processed with the SUN-1 segmentation parameters. However, successful channel pairing specifically depends on replacing lowercase `sun1` with `dapi` in the SUN-1 base name. Use the naming pattern above to avoid unmatched files.

## Requirements

- Python 3
- Cellpose 4
- NumPy
- pandas
- scikit-image
- tqdm

Install the required packages in an isolated environment appropriate for the workstation and GPU configuration. Cellpose GPU support additionally requires a compatible PyTorch/CUDA installation. CPU execution is available through `--cpu`.

## Usage

```bash
python sun1_dapi_cellpose_overlap_analysis.py INPUT_DIRECTORY OUTPUT_DIRECTORY
```

Example:

```bash
python sun1_dapi_cellpose_overlap_analysis.py ./to_process ./segmented
```

To run without GPU acceleration:

```bash
python sun1_dapi_cellpose_overlap_analysis.py ./to_process ./segmented --cpu
```

To choose a different CSV filename:

```bash
python sun1_dapi_cellpose_overlap_analysis.py ./to_process ./segmented --output-csv measurements.csv
```

## Segmentation parameters

Both channels use percentile normalization from the 1st to the 99th percentile and an expected object diameter of 35 pixels.

| Channel | Flow threshold | Cell-probability threshold |
| --- | ---: | ---: |
| DAPI | 0.2 | 3.0 |
| SUN-1 | 0.4 | -1.0 |

The script saves the parameters in each segmentation `.npy` file and writes them as comment lines at the beginning of the results CSV.

## Outputs

For each input image, the output directory receives:

- a labeled 16-bit TIFF mask: `<image_id>_mask_<channel>.tif`
- a NumPy segmentation record containing the mask, flow output, parameters, and source filename: `<image_id>_mask_<channel>_seg.npy`

The default summary file is `sun1_dapi_measurements.csv`. Each retained SUN-1 object contributes one row with:

- genotype and image identifier
- SUN-1 label and area
- DAPI-overlap area and DAPI-overlap fraction (`DAPI-overlap area / SUN-1 area`)
- solidity, circularity, eccentricity, concavity index, and a combined shape index
- shape class: `crescent` when `1 - solidity > 0.15`; otherwise `full`

## Filtering details

The implemented filters retain a SUN-1 object only when:

```text
DAPI-overlap area > 0
and
DAPI-overlap area >= 0.3 × mean SUN-1 object area in the same image
```

This second rule uses the mean SUN-1 area for the image; it is not a direct `DAPI-overlap fraction >= 0.3` filter. The overlap fraction is calculated and exported but is not itself used for filtering.

## Reproducibility notes

- The cleaned script replaces the original workstation-specific input and output paths with command-line arguments.
- The segmentation parameters, measurements, filtering rules, and shape classification are unchanged from the supplied analysis script.
- Do not overwrite or discard the original images, manually prepared channel files, or editable Photoshop workflow document; keep them with the primary-data archive.
