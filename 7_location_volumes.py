import os
import glob
import pandas as pd
import nibabel as nib
import numpy as np
import json

# 6. Classify lesion voxel locations using masks for WM, GM, juxtacortical region, cerebellum and brain stem

def load_codes(file_path):
    with open(file_path, 'r') as f:
        return json.load(f)

def calculate_volume(mask, tissue_mask):
    intersection = mask * tissue_mask / 100
    return np.sum(intersection)

def calculate_binary_volume(mask, tissue_mask):
    intersection = np.logical_and(mask, tissue_mask)
    return np.sum(intersection)

def process_sets():
    print("Starting volume processing...")
    sets = ['set1', 'set3']
    base_dir = 'workset/'
    t2_dir = 'workset_t2/'
    mask_dir = 'masks/'
    output_dir = 'csv/'
    expected_shape = (182, 218, 182)
    codes_t1_path = 'codes.txt'
    codes_t2_path = 'codes_t2.txt'

    if not os.path.exists(output_dir):
        os.makedirs(output_dir)

    codes_t1 = load_codes(codes_t1_path)
    codes_t2 = load_codes(codes_t2_path)

    tissue_masks = {
        'wm': nib.load(os.path.join(mask_dir, 'wm.nii.gz')).get_fdata(),
        'gm': nib.load(os.path.join(mask_dir, 'gm.nii.gz')).get_fdata(),
        'juxta': nib.load(os.path.join(mask_dir, 'juxta.nii.gz')).get_fdata(),
        'periventricular': nib.load(os.path.join(mask_dir, 'periventricular.nii.gz')).get_fdata(),
        'cerebellum': nib.load(os.path.join(mask_dir, 'cerebellum.nii.gz')).get_fdata(),
        'stem': nib.load(os.path.join(mask_dir, 'stem.nii.gz')).get_fdata()
    }

    for key, mask in tissue_masks.items():
        if mask.shape != expected_shape:
            raise ValueError(f"Tissue mask {key} has incorrect shape")

    timepoints = [('t1', base_dir, codes_t1), ('t2', t2_dir, codes_t2)]

    for s in sets:
        for tp_label, dir_root, codes_dict in timepoints:
            print(tp_label)
            if tp_label == "t2":
                maskfile = "_reg_erodil.nii.gz"
            else:
                maskfile = "_reg_erodil.nii.gz"
            path = os.path.join(dir_root, s, '*{}'.format(maskfile))
            print(path)
            files = glob.glob(path)

            for i, file_path in enumerate(files):
                filename = os.path.basename(file_path)
                patient_code = filename.split(maskfile)[0]

                patient_id = None
                field_strength = None
                for key, val in codes_dict.items():
                    if val == patient_code:
                        parts = key.split('_')
                        if tp_label == 't2' and '_S2_' in key:
                            patient_id = parts[0]
                            field_strength = parts[2]
                        else:
                            patient_id, field_strength = parts[0], parts[1]
                        break

                print(f"Extracted patient_id: {patient_id}, field_strength: {field_strength}")
                if not patient_id:
                    continue

                lesion_img = nib.load(file_path)
                lesion_mask = lesion_img.get_fdata()

                if lesion_mask.shape != expected_shape:
                    raise ValueError(f"Lesion mask {filename} has incorrect shape")

                data = {
                    'patient_code': patient_code,
                    'patient_id': patient_id,
                    'field_strength': field_strength,
                    'timepoint': tp_label,
                    'set': s,
                    'total_lesion_volume': np.sum(lesion_mask),
                    'wm_lesion_volume': calculate_volume(lesion_mask, tissue_masks['wm']),
                    'gm_lesion_volume': calculate_volume(lesion_mask, tissue_masks['gm']),
                    'juxta_lesion_volume': calculate_volume(lesion_mask, tissue_masks['juxta']),
                    'periventricular_lesion_volume': calculate_binary_volume(lesion_mask, tissue_masks['periventricular']),
                    'cerebellar_lesion_volume': calculate_binary_volume(lesion_mask, tissue_masks['cerebellum']),
                    'stem_lesion_volume': calculate_volume(lesion_mask, tissue_masks['stem'])
                }

                df = pd.DataFrame([data])
                output_path = os.path.join(output_dir, f'{patient_code}_volumes.csv')

                if os.path.exists(output_path):
                    df.to_csv(output_path, mode='a', header=False, index=False)
                else:
                    df.to_csv(output_path, mode='w', header=True, index=False)

    all_files = glob.glob(os.path.join(output_dir, '*_volumes.csv'))
    if all_files:
        master_output = os.path.join(output_dir, 'all_patients_volumes.csv')
        files_to_read = [f for f in all_files if os.path.abspath(f) != os.path.abspath(master_output)]
        combined_df = pd.concat([pd.read_csv(f) for f in files_to_read], ignore_index=True)
        combined_df.to_csv(master_output, index=False)

    print("Processing complete.")

if __name__ == "__main__":
    process_sets()
