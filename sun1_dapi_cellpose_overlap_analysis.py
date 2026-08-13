#!/usr/bin/env python3
"""Segment SUN-1 and DAPI images and quantify their spatial overlap."""

import argparse
import os
import warnings
from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd
from cellpose import io, models
from skimage.io import imsave
from skimage.measure import regionprops
from tqdm import tqdm


warnings.filterwarnings("ignore")


PARAMS = {
    "dapi": {
        "channels": [0, 0],
        "diameter": 35,
        "flow_threshold": 0.2,
        "cellprob_threshold": 3.0,
        "normalize": [1, 99],
    },
    "sun1": {
        "channels": [0, 0],
        "diameter": 35,
        "flow_threshold": 0.4,
        "cellprob_threshold": -1.0,
        "normalize": [1, 99],
    },
}


def parse_args():
    parser = argparse.ArgumentParser(
        description=(
            "Segment paired SUN-1 and DAPI images with Cellpose 4 and export "
            "per-SUN-1-object overlap and shape measurements."
        )
    )
    parser.add_argument("input_dir", type=Path, help="Directory containing input images")
    parser.add_argument("output_dir", type=Path, help="Directory for masks and CSV output")
    parser.add_argument(
        "--output-csv",
        default="sun1_dapi_measurements.csv",
        help="CSV filename (default: sun1_dapi_measurements.csv)",
    )
    parser.add_argument(
        "--cpu",
        action="store_true",
        help="Run Cellpose on the CPU instead of requesting GPU acceleration",
    )
    return parser.parse_args()


def segment_images(input_dir, output_dir, model):
    image_files = [
        filename
        for filename in os.listdir(input_dir)
        if filename.endswith((".tif", ".png", ".jpg"))
    ]

    for filename in tqdm(image_files, desc="Segmenting images"):
        image_path = input_dir / filename
        stain = "dapi" if "dapi" in filename.lower() else "sun1"
        base_id = image_path.stem

        image = io.imread(image_path)
        parameters = PARAMS[stain]
        p1, p99 = np.percentile(image, parameters["normalize"])
        normalized_image = (
            (image - p1) / (p99 - p1) * 255
        ).clip(0, 255).astype(np.uint8)

        masks, flows, _styles = model.eval(
            [normalized_image],
            diameter=parameters["diameter"],
            flow_threshold=parameters["flow_threshold"],
            cellprob_threshold=parameters["cellprob_threshold"],
        )

        mask = masks[0]
        flow = flows[0]
        mask_tif = output_dir / f"{base_id}_mask_{stain}.tif"
        mask_npy = output_dir / f"{base_id}_mask_{stain}_seg.npy"

        imsave(mask_tif, mask.astype(np.uint16))

        segmentation_data = {
            "masks": mask,
            "flows": flow,
            "diameter": parameters["diameter"],
            "flow_threshold": parameters["flow_threshold"],
            "cellprob_threshold": parameters["cellprob_threshold"],
            "channels": parameters["channels"],
            "normalize": parameters["normalize"],
            "image_file": filename,
        }
        np.save(mask_npy, segmentation_data)


def measure_overlap(output_dir):
    results = []
    mask_files = [
        filename
        for filename in os.listdir(output_dir)
        if filename.endswith("_mask_sun1_seg.npy")
    ]

    for sun1_filename in tqdm(mask_files, desc="Measuring overlap"):
        base_id = sun1_filename.replace("_mask_sun1_seg.npy", "")
        dapi_id = base_id.replace("sun1", "dapi")
        dapi_filename = dapi_id + "_mask_dapi_seg.npy"
        genotype = base_id.split("_")[0]

        sun1_path = output_dir / sun1_filename
        dapi_path = output_dir / dapi_filename

        if not dapi_path.exists():
            print(f"Missing DAPI for {base_id}")
            continue

        sun1_data = np.load(sun1_path, allow_pickle=True).item()
        dapi_data = np.load(dapi_path, allow_pickle=True).item()
        sun1 = sun1_data["masks"]
        dapi = dapi_data["masks"] > 0

        if sun1.max() == 0:
            continue

        sun1_regions = regionprops(sun1)
        if not sun1_regions:
            continue

        average_sun1_area = np.mean([len(region.coords) for region in sun1_regions])

        for region in sun1_regions:
            coordinates = region.coords
            area = region.area
            overlap = np.sum(dapi[coordinates[:, 0], coordinates[:, 1]])
            overlap_fraction = overlap / area if area > 0 else 0

            if overlap == 0:
                continue
            if overlap < 0.3 * average_sun1_area:
                continue

            perimeter = region.perimeter if region.perimeter > 0 else 1
            circularity = 4 * np.pi * area / (perimeter**2)
            solidity = region.solidity
            eccentricity = region.eccentricity
            concavity_index = 1 - solidity
            shape_index = concavity_index + (1 - circularity) + eccentricity
            shape_class = "crescent" if concavity_index > 0.15 else "full"

            results.append(
                {
                    "genotype": genotype,
                    "image_id": base_id,
                    "sun1_label": region.label,
                    "sun1_area": area,
                    "dapi_overlap_area": overlap,
                    "dapi_overlap_fraction": overlap_fraction,
                    "solidity": solidity,
                    "circularity": circularity,
                    "eccentricity": eccentricity,
                    "concavity_index": concavity_index,
                    "shape_index": shape_index,
                    "shape_class": shape_class,
                }
            )

    return pd.DataFrame(results)


def export_results(dataframe, output_dir, output_csv):
    csv_path = output_dir / output_csv
    header_lines = [
        f"# Generated on: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}",
        "# Model: cellpose (super generalist)",
        "# DAPI parameters:",
    ]
    header_lines += [f"#   {key}: {value}" for key, value in PARAMS["dapi"].items()]
    header_lines += ["# SUN1 parameters:"]
    header_lines += [f"#   {key}: {value}" for key, value in PARAMS["sun1"].items()]

    with csv_path.open("w", encoding="utf-8") as output_handle:
        for line in header_lines:
            output_handle.write(line + "\n")

    dataframe.to_csv(csv_path, mode="a", index=False)
    print(f"Done. Saved {len(dataframe)} measurements to {csv_path}")


def main():
    args = parse_args()
    if not args.input_dir.is_dir():
        raise NotADirectoryError(f"Input directory not found: {args.input_dir}")

    args.output_dir.mkdir(parents=True, exist_ok=True)
    model = models.CellposeModel(gpu=not args.cpu)
    segment_images(args.input_dir, args.output_dir, model)
    dataframe = measure_overlap(args.output_dir)
    export_results(dataframe, args.output_dir, args.output_csv)


if __name__ == "__main__":
    main()
