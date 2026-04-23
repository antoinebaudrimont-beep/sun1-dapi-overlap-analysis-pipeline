import os
import numpy as np
import pandas as pd
from skimage.io import imsave
from skimage.measure import regionprops
from cellpose import models, io
from tqdm import tqdm
from datetime import datetime
import warnings
warnings.filterwarnings("ignore")
# === USER SETTINGS ===
input_dir = '/Volumes/Antoine_5/PostDocVienna/Dimitra_VRK1/Cluster_dna/Figure_2/to_process'
output_dir = '/Volumes/Antoine_5/PostDocVienna/Dimitra_VRK1/Cluster_dna/Figure_2/segmented'
output_csv = 'sun1_dapi_measurements.csv'
use_gpu = True

# === Cellpose 4 Model Setup (Super Generalist) ===
# model_type = 'cellpose'  # Super generalist model in Cellpose 4
model = models.CellposeModel(gpu=True)
# === Parameters per stain ===
params = {
    'dapi': {
        'channels': [0, 0],
        'diameter': 35,
        'flow_threshold': 0.1,
        'cellprob_threshold': 2.0,
        'normalize': [1, 99],
    },
    'sun1': {
        'channels': [0, 0],
        'diameter': 35,
        'flow_threshold': 0.4,
        'cellprob_threshold': -1.0,
        'normalize': [1, 99],
    }
}

# === Ensure output directory exists ===
os.makedirs(output_dir, exist_ok=True)
results = []

# === STEP 1: SEGMENTATION ===
image_files = [f for f in os.listdir(input_dir) if f.endswith(('.tif', '.png', '.jpg'))]

for fname in tqdm(image_files, desc="Segmenting images"):
    fpath = os.path.join(input_dir, fname)
    stain = 'dapi' if 'dapi' in fname.lower() else 'sun1'
    base_id = os.path.splitext(fname)[0]
    genotype = base_id.split('_')[0]

    img = io.imread(fpath)
    p = params[stain]
    p1, p99 = np.percentile(img, p['normalize'])
    img_norm = ((img - p1) / (p99 - p1) * 255).clip(0, 255).astype(np.uint8)

    masks, flows, styles = model.eval(
        [img_norm],
        diameter=p['diameter'],
        flow_threshold=p['flow_threshold'],
        cellprob_threshold=p['cellprob_threshold']
    )

    mask = masks[0]
    flow = flows[0]
    mask_tif = os.path.join(output_dir, f'{base_id}_mask_{stain}.tif')
    mask_npy = os.path.join(output_dir, f'{base_id}_mask_{stain}_seg.npy')

    imsave(mask_tif, mask.astype(np.uint16))

    seg_dict = {
        'masks': mask,
        'flows': flow,
        'diameter': p['diameter'],
        'flow_threshold': p['flow_threshold'],
        'cellprob_threshold': p['cellprob_threshold'],
        'channels': p['channels'],
        'normalize': p['normalize'],
        'image_file': fname
    }
    np.save(mask_npy, seg_dict)

# === STEP 2: MEASUREMENT ===
mask_files = [f for f in os.listdir(output_dir) if f.endswith('_mask_sun1_seg.npy')]

for sun1_file in tqdm(mask_files, desc="Measuring overlap"):
    base_id = sun1_file.replace('_mask_sun1_seg.npy', '')
    dapi_id = base_id.replace('sun1', 'dapi')
    dapi_file = dapi_id + '_mask_dapi_seg.npy'
    genotype = base_id.split('_')[0]

    sun1_path = os.path.join(output_dir, sun1_file)
    dapi_path = os.path.join(output_dir, dapi_file)

    if not os.path.exists(dapi_path):
        print(f"⚠️ Missing DAPI for {base_id}")
        continue

    sun1_data = np.load(sun1_path, allow_pickle=True).item()
    dapi_data = np.load(dapi_path, allow_pickle=True).item()
    sun1 = sun1_data['masks']
    dapi = dapi_data['masks'] > 0

    if sun1.max() == 0:
        continue

    sun1_regions = regionprops(sun1)
    if not sun1_regions:
        continue

    avg_sun1_area = np.mean([len(r.coords) for r in sun1_regions])

    for region in sun1_regions:
        coords = region.coords
        area = region.area
        overlap = np.sum(dapi[coords[:, 0], coords[:, 1]])
        overlap_fraction = overlap / area if area > 0 else 0

        # FILTERS
        if overlap == 0:
            continue
        if overlap < 0.3 * avg_sun1_area:
            continue

        # SHAPE DESCRIPTORS
        perimeter = region.perimeter if region.perimeter > 0 else 1
        circularity = 4 * np.pi * area / (perimeter ** 2)
        solidity = region.solidity
        eccentricity = region.eccentricity
        concavity_index = 1 - solidity
        shape_index = concavity_index + (1 - circularity) + eccentricity
        shape_class = "crescent" if concavity_index > 0.15 else "full"

        results.append({
            'genotype': genotype,
            'image_id': base_id,
            'sun1_label': region.label,
            'sun1_area': area,
            'dapi_overlap_area': overlap,
            'dapi_overlap_fraction': overlap_fraction,
            'solidity': solidity,
            'circularity': circularity,
            'eccentricity': eccentricity,
            'concavity_index': concavity_index,
            'shape_index': shape_index,
            'shape_class': shape_class
        })

# === STEP 3: Export CSV with Header ===
df = pd.DataFrame(results)
csv_path = os.path.join(output_dir, output_csv)

header_lines = [
    f"# Generated on: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}",
    "# Model: cellpose (super generalist)",
    "# DAPI parameters:"
]
header_lines += [f"#   {k}: {v}" for k, v in params['dapi'].items()]
header_lines += ["# SUN1 parameters:"]
header_lines += [f"#   {k}: {v}" for k, v in params['sun1'].items()]

with open(csv_path, 'w') as f:
    for line in header_lines:
        f.write(line + '\n')

df.to_csv(csv_path, mode='a', index=False)

print(f"✅ Done! Saved {len(df)} measurements to {output_csv} with parameter header.")