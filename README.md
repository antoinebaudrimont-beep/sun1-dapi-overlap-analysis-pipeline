# SUN1/DAPI Cellpose segmentation and overlap analysis

Python workflow for segmenting single-channel SUN1 and DAPI images with Cellpose and quantifying DAPI overlap within SUN1-labelled objects.

This pipeline was used after manual ROI definition of the first rows of germ cells after meiotic entry. The ROI was selected manually in Adobe Photoshop, channels were exported as individual `.tif` files, and each channel was then segmented separately in Python using Cellpose.

## Suggested script name

Current file:
`batch_segment_cellpose_4_measure_analyse_fig2.py`

Suggested clearer name:
`sun1_dapi_cellpose_overlap_pipeline.py`

Alternative shorter name:
`sun1_dapi_overlap_analysis.py`

The first option is the most descriptive and is a better choice for a shared lab repository.

## What the script does

The script performs three main steps:

1. **Segment single-channel images with Cellpose**
   - Detects whether an input image is `dapi` or `sun1` from the filename.
   - Applies channel-specific normalization and Cellpose parameters.
   - Saves labelled masks as `.tif` and Cellpose-related segmentation data as `.npy`.

2. **Measure DAPI overlap within SUN1 objects**
   - Matches each SUN1 segmentation file to the corresponding DAPI segmentation file.
   - Measures, for each SUN1 object:
     - SUN1 area
     - DAPI overlap area
     - DAPI overlap fraction
     - solidity
     - circularity
     - eccentricity
     - concavity index
     - shape index
     - shape class (`crescent` or `full`)

3. **Export results to CSV**
   - Writes a CSV file containing per-object measurements.
   - Adds a header with timestamp and segmentation parameters for reproducibility.

## Expected input

The script expects single-channel image files in the input folder.

Supported file types:
- `.tif`
- `.png`
- `.jpg`

Filenames must contain either `dapi` or `sun1` so the script can assign the correct segmentation parameters.

The script also assumes that paired SUN1 and DAPI images can be matched through the filename, because during quantification it replaces `sun1` with `dapi` in the base name.

## Outputs

For each input image, the pipeline writes:
- labelled mask image: `*_mask_<stain>.tif`
- segmentation metadata: `*_mask_<stain>_seg.npy`

It also writes one summary table:
- `sun1_dapi_measurements.csv`

## Main parameters currently hard-coded in the script

### DAPI
- diameter: `35`
- flow threshold: `0.1`
- cell probability threshold: `2.0`
- normalization percentiles: `[1, 99]`

### SUN1
- diameter: `35`
- flow threshold: `0.4`
- cell probability threshold: `-1.0`
- normalization percentiles: `[1, 99]`

## Filtering logic

Only SUN1 objects are retained if:
- they overlap DAPI
- their DAPI overlap area is at least `30%` of the mean SUN1 object area in that image

Objects with no overlap, or with very small overlap, are excluded before downstream quantification.

## Dependencies

The script imports:
- `numpy`
- `pandas`
- `scikit-image`
- `cellpose`
- `tqdm`

A working Python environment with Cellpose installed is required.

## Important points before sharing in the lab GitLab

Before uploading, it would be better to edit the script so that these values are not hard-coded:
- `input_dir`
- `output_dir`
- `output_csv`
- `gpu=True` inside the model definition

At the moment the script contains absolute local paths specific to one machine. For a shared repository, these should ideally be replaced by command-line arguments or a small configuration block that users can edit easily.

Also note:
- `use_gpu = True` is defined but not actually used, because the model is initialized with `gpu=True` directly.
- the script assumes filename consistency between SUN1 and DAPI images
- the workflow starts from manually prepared single-channel images, not from raw multichannel microscopy files

## Recommended repository contents

A practical folder would contain:
- `sun1_dapi_cellpose_overlap_pipeline.py`
- `README.md`
- one flattened workflow figure such as `pipeline_overview.png`
- optionally the editable Photoshop file if the lab expects to modify the figure

## Should the Photoshop file also be exported as PNG?

Yes, most likely.

A flattened `.png` is useful because:
- everyone can open it immediately without Photoshop
- it serves as a quick visual summary of the workflow
- it makes the repository easier to understand at a glance
- it is better suited for GitLab preview and web viewing

My recommendation:
- **upload the PNG for documentation**
- **keep the Photoshop file only if future editing is realistically needed**

If you want to keep the repository light and clean, the PNG is the more important file. The Photoshop file is optional.
