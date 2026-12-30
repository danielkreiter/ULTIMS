import nibabel as nib
import numpy as np
import os
import os.path as op
from glob import glob
import sys
import json
import time
import pandas as pd

code_file = "work_directory/codes_t2.txt"
code_file_orig = "work_directory/codes.txt"
label_file = "labels/ITKSNAP_labels_ULTIMS_bin.txt"
workset_path = "work_directory/workset_t2"
nii_path = "work_directory/nii_t2"
nii_path_orig = "work_directory/nii"
mni152 = "~/fsl/data/standard/MNI152_T1_1mm.nii.gz"

nii_directory = os.fsencode(nii_path)
set_n = 1
perform_sets = [1, 3]
sets = [["T1_MPRAGE", "T2star", "T2star_MIP"], [],["T1_MPRAGE", "T2star", "T2star_MIP", "FLAIR"]]

included_3t = {"T1_MPRAGE" : "t1_mprage_sag_p2_0.8-0.8-0.8_2", "T2star" : "t2_swi_tra_p2_384_1.2mm_5", "T2star_MIP" : "t2_swi_tra_p2_384_1.2mm_4", "FLAIR": "t2_3D_FLAIR_v2_1x1x1mm_3"}
included_7t = {"T1_MPRAGE" : "MP2RAGE_UP_denoised", "T2star" : "ke_gre_clear-swi0px0p3x1p2_G2_13", "T2star_MIP" : "ke_gre_clear-swi0px0p3x1p2_G2_12", "FLAIR" : "FLAIR_UP_14"}
included_94t = {"T1_MPRAGE" : "dt_a_tfl_ptx_trFOCI", "T2star" : "ke_gre_aspire_0p3slc1p2_v2betaClearSWIbipo_80V_t2s", "T2star_MIP" : "ke_gre_aspire_0p3slc1p2_v2betaClearSWIbipo_80V_mip"}

mni152_segs = {}

redo = False

with open(code_file) as code_json:
    print("Opening code file")
    codes = json.load(code_json)
    for workset in sets:
        print("Working on set {}".format(set_n))
        if not set_n in perform_sets:
            set_n += 1
            continue
        mni152_segs[set_n] = []
        for origin, code in codes.items():

            print("🩻 {} of set {}".format(code, set_n))

            field_strength = "3T"
            included_set = included_3t
            if "7T" in origin:
                included_set = included_7t
                field_strength = "7T"
            elif "94T" in origin:
                included_set = included_94t
                field_strength = "94T"

            if not "{}_{}".format(set_n, field_strength) in mni152_segs.keys():
                mni152_segs["{}_{}".format(set_n, field_strength)] = []

            ref_t1 = "{}/{}_{}.nii.gz".format(nii_path, code, included_set["T1_MPRAGE"])
            anat_folder = "{}/{}_{}.anat".format(nii_path, code, included_set["T1_MPRAGE"])
            anat_check = False
            if op.isdir(anat_folder):
                anat_check = True
                print("- ✅ .anat folder available")
            else:
                print("- ❌ .anat folder not available: {}".format(anat_folder))

            segmentation = "{}/set{}/{}.nii.gz".format(workset_path, set_n, code)
            binary_segmentation = "{}/set{}/{}_binary.nii.gz".format(workset_path, set_n, code)
            binary_check = op.isfile(binary_segmentation)
            seg_check = False
            if op.isfile(segmentation) or binary_check:
                seg_check = True
                print("- ✅ segmentation available")
                if not binary_check or redo:
                    print("- Create binary lesion segmentation masks")
                    orig_seg = nib.load(segmentation)
                    orig_seg_data = orig_seg.get_fdata()
                    seg_edit = np.array(np.where(orig_seg_data > 0, 1, 0), dtype=np.int16)
                    new_image = nib.Nifti1Image(seg_edit, affine=orig_seg.affine)

                    new_image.to_filename(binary_segmentation)
            else:
                print("- ❌ segmenation not available: {}".format(segmentation))

            print("- Smoothen lesion segmentation")
            erodil_segmentation = "{}/set{}/{}_binary_erodil.nii.gz".format(workset_path, set_n, code)
            if not op.isfile(erodil_segmentation):
                os.system("./helper/dilate.sh {} 1 {} 2".format(binary_segmentation, "tmp_dilation.nii.gz"))
                os.system("./helper/erode.sh {} 1 {} 2".format("tmp_dilation.nii.gz", erodil_segmentation))

            if set_n == 3:
                print("- Determining clusters")
                if op.isfile("csv_update/{}_clusters.csv".format(code)):
                    print("- ✅ Clusters already checked")
                else:
                    os.system("fsl-cluster --in={} -t 1 --mm --connectivity=6 > csv_update/{}_clusters.csv".format(erodil_segmentation, code))

                lesions = pd.read_csv("csv_update/{}_clusters.csv".format(code), sep="\t")
                print("- ✅ Loaded cluster CSV of {} lesions".format(len(lesions)))

            if anat_check and seg_check:
                mni152_seg = "{}/set{}/{}_reg.nii.gz".format(workset_path, set_n, code)
                mni152_segs[set_n].append(mni152_seg)
                mni152_segs["{}_{}".format(set_n, field_strength)].append(mni152_seg)

                registration_check = op.isfile(mni152_seg)
                if registration_check and not redo:
                    print("- Already registered to MNI 152")
                else:
                    patient_id = origin.split("_S2_")[0]
                    code_orig_file_data = {}
                    with open(code_file_orig) as f:
                        original_codes = json.load(f)
                    for k, v in original_codes.items():
                        if patient_id in k:
                            code_orig_file_data[k] = v

                    target_key = "{}_{}".format(patient_id, field_strength)
                    code_t1 = None
                    for k in code_orig_file_data.keys():
                        if target_key in k:
                            code_t1 = code_orig_file_data[k]
                            break

                    if code_t1:
                        orig_t1 = glob("{}/{}_*.anat/T1_orig.nii.gz".format(nii_path_orig, code_t1))[0]
                        orig_orig2roi = glob("{}/{}_*.anat/T1_orig2roi.mat".format(nii_path_orig, code_t1))[0]
                        orig_mnilin = glob("{}/{}_*.anat/T1_to_MNI_lin.mat".format(nii_path_orig, code_t1))[0]
                    else:
                        raise ValueError("Could not find T1 code for {} {}".format(target_key, code_orig_file_data.keys()))

                    print("- Running transformations...")
                    os.system("fslmaths {}/set{}/{}_mni.nii.gz -thr 0.12 -bin {}/set{}/{}_reg.nii.gz".format(workset_path, set_n, code, workset_path, set_n, code))

                print("- Smoothen MNI152 lesion segmentation")
                erodil_mni152_segmentation = "{}/set{}/{}_reg_erodil.nii.gz".format(workset_path, set_n, code)
                if not op.isfile(erodil_mni152_segmentation):
                    os.system("./helper/dilate.sh {} 1 {} 2".format(mni152_seg, "tmp_dilation.nii.gz"))
                    os.system("./helper/erode.sh {} 1 {} 2".format("tmp_dilation.nii.gz", erodil_mni152_segmentation))


        print("🧠 Calculating cumulative lesion mask for set {}; total {} segs".format(set_n, len(mni152_segs[set_n])))
        for i, seg in enumerate(mni152_segs[set_n][1:]):
            continue
            if i == 0:
                os.system("fslmaths {} -add {} {}/set{}/cumulative_seg_{}.nii.gz".format(mni152_segs[set_n][0], seg, workset_path, set_n, set_n))
                time.sleep(2)
            else:
                os.system("fslmaths {}/set{}/cumulative_seg_{}.nii.gz -add {} {}/set{}/cumulative_seg_{}.nii.gz".format(workset_path, set_n, set_n, seg, workset_path, set_n, set_n))

        for field_strength in ["3T", "7T", "94T"]:
            continue
            print("🧠 Calculating cumulative lesion mask for set {}, field strength {}; total {} segs".format(set_n, field_strength, len(mni152_segs["{}_{}".format(set_n, field_strength)])))
            for j, seg in enumerate(mni152_segs["{}_{}".format(set_n, field_strength)][1:]):
                if j == 0:
                    os.system("fslmaths {} -add {} {}/set{}/cumulative_seg_{}.nii.gz".format(mni152_segs["{}_{}".format(set_n, field_strength)][0], seg, workset_path, set_n, "{}_{}".format(set_n, field_strength)))
                    time.sleep(3)
                else:
                    os.system("fslmaths {}/set{}/cumulative_seg_{}.nii.gz -add {} {}/set{}/cumulative_seg_{}.nii.gz".format(workset_path, set_n, "{}_{}".format(set_n, field_strength), seg, workset_path, set_n, "{}_{}".format(set_n, field_strength)))
        set_n += 1
