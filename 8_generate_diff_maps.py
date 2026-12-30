import os
import json
import glob
import argparse
import subprocess
import pandas as pd
from concurrent.futures import ProcessPoolExecutor
from tqdm import tqdm
import hashlib
import numpy as np
import nibabel as nib
import matplotlib.pyplot as plt
import scipy

# 8. Generate difference maps between field strengths and time points, for which also overview images are created. Also, generate GIFs for clusters with > 50 voxels difference between field strengths

def get_file_hash(filepath):
    if not os.path.exists(filepath):
        return None
    hasher = hashlib.md5()
    with open(filepath, 'rb') as f:
        for chunk in iter(lambda: f.read(4096), b""):
            hasher.update(chunk)
    return hasher.hexdigest()

def process_cluster(args):
    bg_img, m3t, m7t, m94t, identifier, x, y, z, size, frames_dir, output_base, bg_fs = args
    if not all(os.path.exists(m) for m in [m3t, m7t, m94t]):
        return False

    render_cmd = (f"./helper/cluster_seq_render.sh {bg_img} {m3t} {m7t} "
                  f"{m94t} {identifier}_{bg_fs} {x} {y} {z} {size} 10")
    subprocess.run(render_cmd, shell=True)

    gif_path = os.path.join(output_base, f"{identifier}_{bg_fs}.gif")
    ffmpeg_cmd = (f"ffmpeg -y -framerate 3 -pattern_type glob "
                  f"-i '{frames_dir}/{identifier}_{bg_fs}_slice_*.png' {gif_path}")
    subprocess.run(ffmpeg_cmd, shell=True)
    return True

def generate_gifs(work_dir, test_mode=False, selected_patients=None, diff_only=False):
    print("Starting GIF generation process...")
    output_base = "cluster_videos"
    frames_dir = "cluster_frames"
    clusters_csv_dir = "cluster_csv"
    os.makedirs(output_base, exist_ok=True)
    if not diff_only:
        os.makedirs(frames_dir, exist_ok=True)
    os.makedirs(clusters_csv_dir, exist_ok=True)

    nii_dir = os.path.join(work_dir, "nii")
    nii_t2_dir = os.path.join(work_dir, "nii_t2")
    set1_mask_dir = os.path.join(work_dir, "workset/set3_aligned")
    t2_set1_mask_dir = os.path.join(work_dir, "workset_t2/set3_aligned")
    process_dir = "cluster_process"

    patients = set()
    codes_path = os.path.join(work_dir, "codes.txt")
    with open(codes_path, 'r') as f: tp1 = json.load(f)
    codes_t2_path = os.path.join(work_dir, "codes_t2.txt")
    with open(codes_t2_path, 'r') as f: tp2 = json.load(f)

    for key in list(tp1.keys()) + list(tp2.keys()):
        patients.add(key.split('_')[0])

    patient_list = list(patients)
    if selected_patients:
        print(f"Redoing GIFs for selected patients: {selected_patients}")
        patient_list = [p for p in patient_list if p in selected_patients]
        if not diff_only:
            for p in selected_patients:
                for tp in [1, 2]:
                    for fs in ["3T", "7T", "94T"]:
                        for existing_gif in glob.glob(os.path.join(output_base, f"{p}_tp{tp}_*.gif")):
                            os.remove(existing_gif)
                        for existing_frame in glob.glob(os.path.join(frames_dir, f"{p}_tp{tp}_*.png")):
                            os.remove(existing_frame)

    if test_mode:
        print("Test mode enabled. Processing only 1 patient.")
        patient_list = patient_list[:1]

    tasks = []

    for patient in tqdm(patient_list, desc="Analyzing patients"):
        tp_list = [1] if test_mode else [1, 2]

        for tp in tp_list:
            masks = {}
            t1s = {}

            if tp == 1:
                for fs in ["3T", "7T", "94T"]:
                    key = f"{patient}_{fs}"
                    if key in tp1:
                        uid = tp1[key]
                        m_path = os.path.join(set1_mask_dir, f"{uid}_aligned_{fs}.nii.gz")
                        if os.path.exists(m_path): masks[fs] = m_path
                        t1_matches = glob.glob(os.path.join(nii_dir, f"{uid}*.anat", "T1_1mm_mni152.nii.gz"))
                        if t1_matches: t1s[fs] = t1_matches[0]
            else:
                for fs in ["3T", "7T", "94T"]:
                    key = f"{patient}_S2_{fs}"
                    if key in tp2:
                        uid = tp2[key]
                        m_path = os.path.join(t2_set1_mask_dir, f"{uid}_aligned_{fs}.nii.gz")
                        if os.path.exists(m_path): masks[fs] = m_path
                        t1_matches = glob.glob(os.path.join(nii_t2_dir, f"{uid}*.anat", "T1_1mm_mni152.nii.gz"))
                        if t1_matches: t1s[fs] = t1_matches[0]

            if len(masks) < 3:
                continue
            if not diff_only:
                csv_out = os.path.join(clusters_csv_dir, f"{patient}_tp{tp}_clusters.csv")
                #subprocess.run(f"fsl-cluster --in={diff_mask} -t 1 --mm --connectivity=6 > {csv_out}", shell=True)

                if not os.path.exists(csv_out) or os.stat(csv_out).st_size == 0:
                    continue

                df = pd.read_csv(csv_out, sep="\t")
                for idx, row in df.iterrows():
                    voxels = row['Voxels']
                    if voxels > 100 or voxels < 50:
                        continue

                    size = 1200 if voxels < 1000 else (900 if voxels <= 5000 else 750)
                    x, y, z = row['COG X (mm)'], row['COG Y (mm)'], row['COG Z (mm)']
                    cluster_idx = int(row["Cluster Index"])
                    identifier = f"{patient}_tp{tp}_c{cluster_idx}"

                    for bg_fs in ["3T", "7T", "94T"]:
                        if bg_fs not in t1s: continue
                        bg_img = t1s[bg_fs]

                        task_args = (bg_img, masks['3T'], masks['7T'], masks['94T'], identifier, x, y, z, size, frames_dir, output_base, bg_fs)
                        tasks.append(task_args)

    if tasks:
        print(f"\n{len(tasks)} rendering tasks scheduled for parallel processing.")
        response = input("Continue? [y/N]: ").strip().lower()
        if response != "y":
            print("Aborted by user.")
        else:
            print(f"Queueing {len(tasks)} rendering tasks for parallel processing...")
            with ProcessPoolExecutor() as executor:
                list(tqdm(executor.map(process_cluster, tasks), total=len(tasks), desc="Rendering GIFs"))
    else:
        print("No tasks to process.")

    print("Finished generating all GIFs.")

def _find_anat_dir(uid, fs, nii_dir):
    """Find the .anat directory for a given uid and field strength."""
    matches = glob.glob(os.path.join(nii_dir, f"{uid}*.anat"))
    return matches[0] if matches else None


def _ensure_aligned_mask(uid, fs, tp, work_dir, nii_dir, fs7t_uid, fs_tp1_uid=None):
    if fs_tp1_uid is None:
        fs_tp1_uid = uid
    mni_std = os.path.expanduser("~/fsl/data/standard/MNI152_T1_1mm.nii.gz")
    set3_dir = os.path.join(work_dir, "workset/set3")
    t2_set3_dir = os.path.join(work_dir, "workset_t2/set3")
    aligned_dir = (os.path.join(work_dir, "workset/set3_aligned")
                   if tp == 1 else os.path.join(work_dir, "workset_t2/set3_aligned"))
    os.makedirs(aligned_dir, exist_ok=True)

    out_path = os.path.join(aligned_dir, f"{uid}_aligned_{fs}.nii.gz")
    if os.path.exists(out_path):
        return out_path

    if fs == "7T" and tp == 1:
        src_path = os.path.join(set3_dir, f"{uid}_reg_erodil.nii.gz")
        if os.path.exists(src_path):
            subprocess.run(f"cp {src_path} {out_path}", shell=True, check=True)
            return out_path
        print(f"  Warning: {src_path} not found. Skipping.")
        return None

    if tp == 1:
        fs7t_anat = _find_anat_dir(fs7t_uid, "7T", nii_dir)
        if not fs7t_anat:
            print(f"  Warning: Could not find 7T anat dir for {fs7t_uid}. Skipping.")
            return None
        mat_mni = os.path.join(fs7t_anat, "T1_to_MNI_lin.mat")
        mat_orig = os.path.join(fs7t_anat, "T1_orig2roi.mat")
        t1_orig_7t = os.path.join(fs7t_anat, "T1_orig.nii.gz")

        fs_anat = _find_anat_dir(fs_tp1_uid, fs, nii_dir)
        if not fs_anat:
            print(f"  Warning: Could not find {fs} anat dir for {fs_tp1_uid}. Skipping.")
            return None
        mat_fs = os.path.join(fs_anat, "T1_to_FS.mat")

        src_path = os.path.join(set3_dir, f"{uid}_binary_erodil.nii.gz")
        if not os.path.exists(src_path):
            print(f"  Warning: {src_path} not found. Skipping.")
            return None

        temp_path = out_path.replace('.nii.gz', '_temp.nii.gz')
        subprocess.run(
            f"flirt -in {src_path} -ref {t1_orig_7t} "
            f"-applyxfm -init {mat_fs} -out {temp_path}",
            shell=True, check=True
        )
        subprocess.run(
            f"flirt -in {temp_path} -ref {mni_std} "
            f"-applyxfm -init {mat_orig} -out {temp_path}",
            shell=True, check=True
        )
        subprocess.run(
            f"flirt -in {temp_path} -ref {mni_std} "
            f"-applyxfm -init {mat_mni} -out {out_path}",
            shell=True, check=True
        )
        if os.path.exists(temp_path):
            os.remove(temp_path)
        return out_path

    if fs == "7T" and tp == 2:
        fs7t_anat = _find_anat_dir(fs7t_uid, "7T", nii_dir)
        mat_orig = os.path.join(fs7t_anat, "T1_orig2roi.mat")
        if not fs7t_anat:
            print(f"  Warning: Could not find 7T anat dir for {fs7t_uid}. Skipping.")
            return None
        mat_mni = os.path.join(fs7t_anat, "T1_to_MNI_lin.mat")

        src_path = os.path.join(t2_set3_dir, f"{uid}_backtoorig.nii.gz")
        bin_path = out_path.replace('.nii.gz', '_bin.nii.gz')
        temp_path = out_path.replace('.nii.gz', '_temp.nii.gz')
        if not os.path.exists(src_path):
            print(f"  Warning: {src_path} not found. Skipping.")
            return None

        subprocess.run(
            f"fslmaths {src_path} -thr 0.1 -bin {bin_path}",
            shell=True, check=True
        )
        subprocess.run(
            f"flirt -in {bin_path} -ref {mni_std} "
            f"-applyxfm -init {mat_orig} -out {temp_path}",
            shell=True, check=True
        )
        subprocess.run(
            f"flirt -in {temp_path} -ref {mni_std} "
            f"-applyxfm -init {mat_mni} -out {out_path}",
            shell=True, check=True
        )
        for f in [bin_path, temp_path]:
            if os.path.exists(f):
                os.remove(f)
        return out_path

    fs7t_anat = _find_anat_dir(fs7t_uid, "7T", nii_dir)
    if not fs7t_anat:
        print(f"  Warning: Could not find 7T anat dir for {fs7t_uid}. Skipping.")
        return None
    mat_mni = os.path.join(fs7t_anat, "T1_to_MNI_lin.mat")
    t1_orig_7t = os.path.join(fs7t_anat, "T1_orig.nii.gz")
    mat_orig = os.path.join(fs7t_anat, "T1_orig2roi.mat")

    fs_anat = _find_anat_dir(fs_tp1_uid, fs, nii_dir)
    if not fs_anat:
        print(f"  Warning: Could not find {fs} anat dir for {fs_tp1_uid}. Skipping.")
        return None
    mat_fs = os.path.join(fs_anat, "T1_to_FS.mat")

    src_path = os.path.join(t2_set3_dir, f"{uid}_backtoorig.nii.gz")
    bin_path = out_path.replace('.nii.gz', '_bin.nii.gz')
    temp_path = out_path.replace('.nii.gz', '_temp.nii.gz')
    if not os.path.exists(src_path):
        print(f"  Warning: {src_path} not found. Skipping.")
        return None

    subprocess.run(
        f"fslmaths {src_path} -thr 0.1 -bin {bin_path}",
        shell=True, check=True
    )
    subprocess.run(
        f"flirt -in {bin_path} -ref {t1_orig_7t} "
        f"-applyxfm -init {mat_fs} -out {temp_path}",
        shell=True, check=True
    )
    subprocess.run(
        f"flirt -in {temp_path} -ref {mni_std} "
        f"-applyxfm -init {mat_orig} -out {temp_path}",
        shell=True, check=True
    )
    subprocess.run(
        f"flirt -in {temp_path} -ref {mni_std} "
        f"-applyxfm -init {mat_mni} -out {out_path}",
        shell=True, check=True
    )
    for f in [bin_path, temp_path]:
        if os.path.exists(f):
            os.remove(f)
    return out_path


def _find_7t_t1(patient, tp1, tp2, nii_dir, nii_t2_dir):
    """Find the 7T T1 image for a patient (in MNI space), like generate_gifs()."""
    key_tp1 = f"{patient}_7T"
    if key_tp1 in tp1:
        uid = tp1[key_tp1]
        t1_matches = glob.glob(os.path.join(nii_dir, f"{uid}*.anat", "T1_1mm_mni152.nii.gz"))
        if t1_matches:
            return t1_matches[0]
    key_tp2 = f"{patient}_S2_7T"
    if key_tp2 in tp2:
        uid = tp2[key_tp2]
        t1_matches = glob.glob(os.path.join(nii_t2_dir, f"{uid}*.anat", "T1_1mm_mni152.nii.gz"))
        if t1_matches:
            return t1_matches[0]
    return None


def _generate_overview_aligned(work_dir, tp1_codes, tp2_codes, patients, mni_std):
    nii_dir = os.path.join(work_dir, "nii")
    set3_aligned_dir = os.path.join(work_dir, "workset/set3_aligned")
    t2_set3_aligned_dir = os.path.join(work_dir, "workset_t2/set3_aligned")

    for mode in ['tp1', 'tp2']:
        tp = 1 if mode == 'tp1' else 2
        suffix = '_tp1_aligned.png' if mode == 'tp1' else '_tp2_aligned.png'
        output_path = f"overview{suffix}"
        print(f"\nGenerating aligned overview: {output_path}")

        aligned_dir = set3_aligned_dir if tp == 1 else t2_set3_aligned_dir
        bg_img = nib.load(mni_std)
        bg_data = bg_img.get_fdata()

        z_slices = [25, 65, 95, 105, 125]
        patient_rows = []

        for patient in tqdm(patients, desc=f"Aligned overview ({output_path})"):
            row_slices = []
            fs7t_uid = None
            key_7t_tp1 = f"{patient}_7T"
            if key_7t_tp1 in tp1_codes:
                fs7t_uid = tp1_codes[key_7t_tp1]

            masks = {}
            if not fs7t_uid:
                print(f"  Warning: No 7T TP1 data for {patient}, skipping all FS at TP{tp}")
            else:
                for fs in ["3T", "7T", "94T"]:
                    key = f"{patient}_S2_{fs}" if tp == 2 else f"{patient}_{fs}"
                    codes = tp2_codes if tp == 2 else tp1_codes
                    if key in codes:
                        uid = codes[key]
                        if fs == "7T":
                            fs_tp1_uid = fs7t_uid
                        elif tp == 2:
                            key_tp1 = f"{patient}_{fs}"
                            fs_tp1_uid = tp1_codes.get(key_tp1)
                        else:
                            fs_tp1_uid = uid
                        if not fs_tp1_uid:
                            print(f"  Warning: No TP1 uid for {patient} {fs}, skipping.")
                            continue
                        path = _ensure_aligned_mask(uid, fs, tp, work_dir, nii_dir, fs7t_uid, fs_tp1_uid)
                        if path:
                            masks[fs] = nib.load(path).get_fdata()

            if len(masks) < 3:
                continue

            # Compute brain bounding box from MNI background
            y_indices, x_indices, _ = np.where(bg_data > 0)
            if len(y_indices) == 0:
                continue
            y_min, y_max = int(y_indices.min()), int(y_indices.max()) + 1
            x_min, x_max = int(x_indices.min()), int(x_indices.max()) + 1

            for z in z_slices:
                slice_bg = np.rot90(bg_data[y_min:y_max, x_min:x_max, z], k=1) / np.max(bg_data)
                slice_img = np.stack([slice_bg] * 3, axis=-1)

                z_start = max(0, z - 1)
                z_end = min(bg_data.shape[2], z + 2)

                cum_masks = {}
                for fs in ["3T", "7T", "94T"]:
                    d = masks[fs][y_min:y_max, x_min:x_max, z_start:z_end]
                    cum_masks[fs] = np.rot90(np.sum(d, axis=2) > 0.5, k=1)

                for mask, color in [
                    (cum_masks['3T'] & ~cum_masks['7T'] & ~cum_masks['94T'],  (1, 0, 0)),
                    (~cum_masks['3T'] & cum_masks['7T'] & ~cum_masks['94T'],  (0, 1, 0)),
                    (~cum_masks['3T'] & ~cum_masks['7T'] & cum_masks['94T'],  (0, 0, 1)),
                    (cum_masks['3T'] & cum_masks['7T'] & ~cum_masks['94T'],   (1, 1, 0)),
                    (cum_masks['3T'] & ~cum_masks['7T'] & cum_masks['94T'],   (1, 0, 1)),
                    (~cum_masks['3T'] & cum_masks['7T'] & cum_masks['94T'],   (0, 1, 1)),
                    (cum_masks['3T'] & cum_masks['7T'] & cum_masks['94T'],    (1, 1, 1)),
                ]:
                    for c in range(3):
                        slice_img[mask, c] = slice_img[mask, c] * 0.5 + color[c] * 0.9

                row_slices.append(slice_img)

            if row_slices:
                patient_rows.append((patient, np.hstack(row_slices)))

        if not patient_rows:
            print(f"No patient data found for aligned overview ({output_path}).")
            continue

        # Layout: two columns
        n_patients = len(patient_rows)
        col1_size = (n_patients + 1) // 2
        row_h, row_w = patient_rows[0][1].shape[:2]

        col1_rows = patient_rows[:col1_size]
        col2_rows = list(patient_rows[col1_size:])
        while len(col2_rows) < col1_size:
            col2_rows.append((None, np.zeros((row_h, row_w, 3), dtype=np.float64)))

        col1_img = np.vstack([r[1] for r in col1_rows])
        col2_img = np.vstack([r[1] for r in col2_rows])
        final_img = np.hstack([col1_img, col2_img])

        fig = plt.figure(figsize=(final_img.shape[1] / 150, final_img.shape[0] / 150), dpi=300)
        ax = fig.add_subplot(111)
        ax.imshow(final_img, aspect='equal')
        ax.axis('off')

        margin = 5
        for i, (name, _) in enumerate(col1_rows):
            if name:
                ax.text(margin, i * row_h + margin + 15, name,
                        fontsize=8, color='white', fontweight='bold',
                        ha='left', va='bottom',
                        bbox=dict(facecolor='black', alpha=0.6, edgecolor='none', pad=1))
        for i, (name, _) in enumerate(col2_rows):
            if name:
                ax.text(row_w + margin, i * row_h + margin + 15, name,
                        fontsize=8, color='white', fontweight='bold',
                        ha='left', va='bottom',
                        bbox=dict(facecolor='black', alpha=0.6, edgecolor='none', pad=1))

        plt.tight_layout(pad=0)
        fig.savefig(output_path, dpi=300, bbox_inches='tight', pad_inches=0)
        plt.close(fig)
        print(f"Aligned overview saved to {output_path}")


def _generate_overview_image(work_dir, tp1, tp2, patients, bg_images, output_path, mode='diff'):
    print(f"Generating overview image: {output_path}")
    set3_mask_dir = os.path.join(work_dir, "workset/set3")
    t2_set3_mask_dir = os.path.join(work_dir, "workset_t2/set3")

    z_slices = [25, 65, 95, 105, 125]
    patient_rows = []
    struct_element = np.ones((3, 3, 3))
    csv_data = []

    for patient in tqdm(patients, desc=f"Generating overview rows ({output_path})"):
        row_slices = []
        bg_path = bg_images.get(patient)
        if not bg_path or not os.path.exists(bg_path):
            continue

        bg_img = nib.load(bg_path)
        bg_data = bg_img.get_fdata()

        y_indices, x_indices, _ = np.where(bg_data > 0)
        if len(y_indices) == 0:
            continue
        y_min, y_max = int(y_indices.min()), int(y_indices.max()) + 1
        x_min, x_max = int(x_indices.min()), int(x_indices.max()) + 1

        masks_tp1 = {}
        masks_tp2 = {}
        for fs in ["3T", "7T", "94T"]:
            key_tp1 = f"{patient}_{fs}"
            if key_tp1 in tp1:
                uid_tp1 = tp1[key_tp1]
                m_path = os.path.join(set3_mask_dir, f"{uid_tp1}_reg_erodil.nii.gz")
                if os.path.exists(m_path): masks_tp1[fs] = m_path
            key_tp2 = f"{patient}_S2_{fs}"
            if key_tp2 in tp2:
                uid_tp2 = tp2[key_tp2]
                m_path = os.path.join(t2_set3_mask_dir, f"{uid_tp2}_reg_erodil.nii.gz")
                if os.path.exists(m_path): masks_tp2[fs] = m_path

        if mode == 'diff' and not (len(masks_tp1) == 3 and len(masks_tp2) == 3):
            pass
        elif mode == 'multiref' and not (len(masks_tp1) == 3 and len(masks_tp2) == 3):
            pass
        elif mode == 'tp1' and len(masks_tp1) != 3:
            pass
        elif mode == 'tp2' and len(masks_tp2) != 3:
            pass
        else:
            try:
                tp1_data = {}
                tp2_data = {}
                if mode in ('diff', 'tp1', 'multiref'):
                    for fs in ["3T", "7T", "94T"]:
                        tp1_data[fs] = nib.load(masks_tp1[fs]).get_fdata()
                if mode in ('diff', 'tp2', 'multiref'):
                    for fs in ["3T", "7T", "94T"]:
                        tp2_data[fs] = nib.load(masks_tp2[fs]).get_fdata()

                if mode == 'diff':
                    for fs in ["3T", "7T", "94T"]:
                        d_tp1 = tp1_data[fs]
                        d_tp2 = tp2_data[fs]
                        new_voxels = (d_tp2 > 0) & (d_tp1 == 0)
                        vol = np.sum(new_voxels) / 1000
                        csv_data.append({'patient_id': patient, 'field_strengths': fs, 'new_lesion_volume': vol})
                elif mode == 'multiref':
                    tp1_union = np.zeros_like(tp1_data["3T"], dtype=bool)
                    for fs in ["3T", "7T", "94T"]:
                        tp1_union = tp1_union | (tp1_data[fs] > 0)
                    for fs in ["3T", "7T", "94T"]:
                        d_tp2 = tp2_data[fs]
                        new_voxels = (d_tp2 > 0) & (~tp1_union)
                        vol = np.sum(new_voxels) / 1000
                        csv_data.append({'patient_id': patient, 'field_strengths': fs, 'new_lesion_volume': vol})

                for z in z_slices:
                    slice_bg = np.rot90(bg_data[y_min:y_max, x_min:x_max, z], k=1) / np.max(bg_data)
                    slice_img = np.stack([slice_bg]*3, axis=-1)

                    z_start = max(0, z - 1)
                    z_end = min(bg_data.shape[2], z + 2)

                    cum_diffs = {}
                    for fs in ["3T", "7T", "94T"]:
                        if mode == 'diff':
                            d_tp1 = tp1_data[fs][y_min:y_max, x_min:x_max, z_start:z_end]
                            d_tp2 = tp2_data[fs][y_min:y_max, x_min:x_max, z_start:z_end]
                            cum_diffs[fs] = np.rot90(np.sum(d_tp2 - d_tp1, axis=2) > 0.5, k=1)
                        elif mode == 'multiref':
                            tp1_union_slice = np.zeros(
                                (y_max - y_min, x_max - x_min, z_end - z_start), dtype=bool
                            )
                            for fs_ref in ["3T", "7T", "94T"]:
                                d_tp1_ref = tp1_data[fs_ref][y_min:y_max, x_min:x_max, z_start:z_end]
                                tp1_union_slice = tp1_union_slice | (d_tp1_ref > 0)
                            d_tp2 = tp2_data[fs][y_min:y_max, x_min:x_max, z_start:z_end]
                            cum_diffs[fs] = np.rot90(np.sum(d_tp2 > 0, axis=2) > 0.5, k=1) & ~np.rot90(np.sum(tp1_union_slice.astype(float), axis=2) > 0.5, k=1)
                        elif mode == 'tp1':
                            d_tp1 = tp1_data[fs][y_min:y_max, x_min:x_max, z_start:z_end]
                            cum_diffs[fs] = np.rot90(np.sum(d_tp1, axis=2) > 0.5, k=1)
                        else:
                            d_tp2 = tp2_data[fs][y_min:y_max, x_min:x_max, z_start:z_end]
                            cum_diffs[fs] = np.rot90(np.sum(d_tp2, axis=2) > 0.5, k=1)

                    for mask, color in [
                        (cum_diffs['3T'] & ~cum_diffs['7T'] & ~cum_diffs['94T'],  (1, 0, 0)),
                        (~cum_diffs['3T'] & cum_diffs['7T'] & ~cum_diffs['94T'],  (0, 1, 0)),
                        (~cum_diffs['3T'] & ~cum_diffs['7T'] & cum_diffs['94T'],  (0, 0, 1)),
                        (cum_diffs['3T'] & cum_diffs['7T'] & ~cum_diffs['94T'],   (1, 1, 0)),
                        (cum_diffs['3T'] & ~cum_diffs['7T'] & cum_diffs['94T'],   (1, 0, 1)),
                        (~cum_diffs['3T'] & cum_diffs['7T'] & cum_diffs['94T'],   (0, 1, 1)),
                        (cum_diffs['3T'] & cum_diffs['7T'] & cum_diffs['94T'],    (1, 1, 1)),
                    ]:
                        for c in range(3):
                            slice_img[mask, c] = slice_img[mask, c] * 0.5 + color[c] * 0.9

                    row_slices.append(slice_img)
            except Exception as e:
                print(f"Error processing {patient}: {e}")

        if row_slices:
            patient_row = np.hstack(row_slices)
            patient_rows.append((patient, patient_row))

    if mode in ('diff', 'multiref') and csv_data:
        csv_path = output_path.replace('.png', '_volumes.csv')
        pd.DataFrame(csv_data).to_csv(csv_path, index=False)

    if not patient_rows:
        print(f"No patient data found for overview ({output_path}).")
        return

    n_patients = len(patient_rows)
    col1_size = (n_patients + 1) // 2
    row_h, row_w = patient_rows[0][1].shape[:2]

    col1_rows = patient_rows[:col1_size]
    col2_rows = list(patient_rows[col1_size:])
    while len(col2_rows) < col1_size:
        col2_rows.append((None, np.zeros((row_h, row_w, 3), dtype=np.float64)))

    col1_img = np.vstack([r[1] for r in col1_rows])
    col2_img = np.vstack([r[1] for r in col2_rows])
    final_img = np.hstack([col1_img, col2_img])

    fig = plt.figure(figsize=(final_img.shape[1] / 150, final_img.shape[0] / 150), dpi=300)
    ax = fig.add_subplot(111)
    ax.imshow(final_img, aspect='equal')
    ax.axis('off')

    margin = 5
    for i, (name, _) in enumerate(col1_rows):
        if name:
            ax.text(margin, i * row_h + margin + 15, name,
                    fontsize=8, color='white', fontweight='bold',
                    ha='left', va='bottom',
                    bbox=dict(facecolor='black', alpha=0.6, edgecolor='none', pad=1))
    for i, (name, _) in enumerate(col2_rows):
        if name:
            ax.text(row_w + margin, i * row_h + margin + 15, name,
                    fontsize=8, color='white', fontweight='bold',
                    ha='left', va='bottom',
                    bbox=dict(facecolor='black', alpha=0.6, edgecolor='none', pad=1))

    plt.tight_layout(pad=0)
    fig.savefig(output_path, dpi=300, bbox_inches='tight', pad_inches=0)
    plt.close(fig)
    print(f"Overview image saved to {output_path}")


def generate_overview(work_dir):
    print("Starting overview image generation...")
    nii_dir = os.path.join(work_dir, "nii")
    nii_t2_dir = os.path.join(work_dir, "nii_t2")

    codes_path = os.path.join(work_dir, "codes.txt")
    with open(codes_path, 'r') as f: tp1 = json.load(f)
    codes_t2_path = os.path.join(work_dir, "codes_t2.txt")
    with open(codes_t2_path, 'r') as f: tp2 = json.load(f)

    patients = sorted(list(set(k.split('_')[0] for k in list(tp1.keys()) + list(tp2.keys()))))

    # MNI template as background for all patients
    mni_std = os.path.expanduser("~/fsl/data/standard/MNI152_T1_1mm.nii.gz")
    mni_bgs = {p: mni_std for p in patients}
    _generate_overview_image(work_dir, tp1, tp2, patients, mni_bgs, "overview_changes.png")

    # Each patient's own 7T T1 MPRAGE as background (fallback to MNI)
    t1_bgs = {}
    for p in patients:
        t1_path = _find_7t_t1(p, tp1, tp2, nii_dir, nii_t2_dir)
        t1_bgs[p] = t1_path if t1_path else mni_std

    _generate_overview_image(work_dir, tp1, tp2, patients, t1_bgs, "overview_changes_t1.png", mode='diff')

    # Timepoint 1 lesion masks only (MNI background)
    _generate_overview_image(work_dir, tp1, tp2, patients, mni_bgs, "overview_tp1.png", mode='tp1')

    # Timepoint 2 lesion masks only (MNI background)
    _generate_overview_image(work_dir, tp1, tp2, patients, mni_bgs, "overview_tp2.png", mode='tp2')

    # MNI background, multiref (timepoint 1 - union of all timepoint 1 field strengths)
    _generate_overview_image(work_dir, tp1, tp2, patients, mni_bgs, "overview_changes_multiref.png", mode='multiref')

    # Patient T1 background, multiref (timepoint 1 - union of all timepoint 1 field strengths)
    _generate_overview_image(work_dir, tp1, tp2, patients, t1_bgs, "overview_changes_t1_multiref.png", mode='multiref')

    # Aligned masks (7T as reference)
    _generate_overview_aligned(work_dir, tp1, tp2, patients, mni_std)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("-gif", action="store_true")
    parser.add_argument("-test", action="store_true")
    parser.add_argument("-overview", action="store_true")
    parser.add_argument("--diffonly", action="store_true")
    parser.add_argument("--patients", nargs='+', help="List of patient IDs to redo")
    args = parser.parse_args()
    if args.gif:
        generate_gifs("../work_directory", test_mode=args.test, selected_patients=args.patients, diff_only=args.diffonly)
    if args.overview:
        generate_overview("../work_directory")
