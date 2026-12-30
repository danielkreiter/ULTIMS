import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.image as mpimg
import os
import os.path as op
import nibabel as nib
import uuid
from glob import glob
import json

# 3. Prepare the ITK-SNAP workspaces for lesion segmentation (timepoint 2)

code_file = "codes.txt"
nii_path = "work_directory/nii"
workset_path = "work_directory/workset"
code_json = json.loads(open(t1_code_file, "r").read())

t2_code_file = "work_directory/codes_t2.txt"
t2_nii_path = "work_directory/nii_t2"
t2_workset_path = "work_directory/workset_t2"
itksnap_path = "/Applications/ITK-SNAP.app/Contents/bin"
label_file = "ITKSNAP_labels_ULTIMS_bin.txt"

t1_included_3t = {"T1_MPRAGE" : "t1_mprage_sag_p2_08-08-08", "T2star" : "SWI_Images", "T2star_MIP" : "mIP_ImagesSW", "FLAIR": "t2_3D_FLAIR_v2_1x1x1mm"}
t1_included_7t = {"T1_MPRAGE" : "MP2RAGE_UP_denoised", "T1_MPRAGE_INV1" : "MP2RAGE_UP_nofatnavs_INV1", "T1_MPRAGE_INV2" : "MP2RAGE_UP_nofatnavs_INV2", "T1_MPRAGE_T1" : "MP2RAGE_UP_nofatnavs_T1_Images", "T2star" : "CLEAR-SWI_ke_gre_clear-swi0px0p3x1p2_G2", "T2star_MIP" : "CLEAR-SWI_mIP_ke_gre_clear-swi0px0p3x1p2_G2", "FLAIR" : "FLAIR_UP"}
t1_included_94t = {"T1_MPRAGE" : "dt_a_tfl_ptx_trFOCI", "T2star" : "CLEAR-SWI_EchoCombined_ke_gre_aspire_0p3slc1p2_v2betaClearSWIbipo", "T2star_MIP" : "CLEAR-SWI_mIP_EchoCombined_ke_gre_aspire_0p3slc1p2_v2betaClearSWI"}
t2_included_3t = {"T1_MPRAGE" : "t1_mprage_sag_p2_0.8-0.8-0.8_2", "T2star" : "t2_swi_tra_p2_384_1.2mm_5", "T2star_MIP" : "t2_swi_tra_p2_384_1.2mm_4", "FLAIR": "t2_3D_FLAIR_v2_1x1x1mm_3"}
t2_included_7t = {"T1_MPRAGE" : "MP2RAGE_UP_denoised", "T1_MPRAGE_INV1" : "MP2RAGE_UP_nofatnavs_3", "T1_MPRAGE_INV2" : "MP2RAGE_UP_nofatnavs_4", "T1_MPRAGE_T1" : "MP2RAGE_UP_nofatnavs_5", "T2star" : "ke_gre_clear-swi0px0p3x1p2_G2_13", "T2star_MIP" : "ke_gre_clear-swi0px0p3x1p2_G2_12", "FLAIR" : "FLAIR_UP_14"}
t2_included_94t = {"T1_MPRAGE" : "dt_a_tfl_ptx_trFOCI", "T2star" : "ke_gre_aspire_0p3slc1p2_v2betaClearSWIbipo_80V_t2s", "T2star_MIP" : "ke_gre_aspire_0p3slc1p2_v2betaClearSWIbipo_80V_mip"}

sets = [["T1_MPRAGE", "T2star", "T2star_MIP", "FLAIR"],["T1_MPRAGE", "T2star", "T2star_MIP", "FLAIR", "T1_MPRAGE_INV1", "T1_MPRAGE_INV2", "T1_MPRAGE_T1"]]
set_n = 2

with open(t2_code_file) as code_json:
    codes = json.load(code_json)
    for workset in sets:
        for origin, code in codes.items():
            print("🩻 {} of set {}".format(code, set_n))
            t1_code = t1_code_json["{}_{}".format(origin.split("_")[0], origin.split("_")[2],)]
            print("- T1 code is {}".format(t1_code))
            t2_included_set = t2_included_3t
            t1_included_set = t1_included_3t
            if "7T" in origin:
                t2_included_set = t2_included_7t
                t1_included_set = t1_included_7t
            elif "94T" in origin:
                t2_included_set = t2_included_94t
                t1_included_set = t1_included_94t

            anatomical_layers = ""

            t1_t1_nii = "{}/{}_{}.nii.gz".format(t1_nii_path, t1_code, t1_included_set["T1_MPRAGE"])
            t2_t1_nii = "{}/{}_{}.nii.gz".format(nii_path, code, included_set["T1_MPRAGE"])

            t2_anat_folder = "{}/{}_{}.anat".format(t2_nii_path, code, included_set["T1_MPRAGE"])
            t1_anat_folder = "{}/{}_{}.anat".format(t1_nii_path, t1_code, t1_included_set["T1_MPRAGE"])
            if op.isdir(t1_anat_folder):
                anat_check = True
                print("- ✅ T1 .anat folder available")
            else:
                print("- ❌ T1 .anat folder not available, aborting: {}".format(t1_anat_folder))
                continue
            if op.isdir(t2_anat_folder):
                anat_check = True
                print("- ✅ T2 .anat folder available")
            else:
                print("- ❌ T2 .anat folder not available, aborting: {}".format(t2_anat_folder))
                continue

            segmentation = "{}/set{}/{}_binary.nii.gz".format(t1_workset_path, set_n, t1_code)

            seg_check = False
            if op.isfile(segmentation):
                seg_check = True
                print("- ✅ segmentation available")
                if op.isfile("{}/T1_time1_to_time2.nii.gz".format(t2_anat_folder)):
                    print("- ✅ Within subject registration available")
                else:
                    print("- ⚙️ running FLIRT")
                    os.system("flirt -in {} -ref {} -out {}/T1_time1_to_time2.nii.gz -omat {}/time1_to_time2.mat -dof 6".format(t1_t1_nii, t2_t1_nii, t2_anat_folder, t2_anat_folder))
                    print("- ✅ Within subject registration")

                print("- ⚙️ Creating/registering segmentation for new workspace")
                new_segmentation = "{}/set{}/{}_binary.nii.gz".format(workset_path, set_n, code)

                os.system("flirt -in {} -ref {} -applyxfm -init {}/time1_to_time2.mat -interp nearestneighbour -out {}".format(segmentation, t2_t1_nii, t2_anat_folder, new_segmentation))

                segmentation = new_segmentation
            else:
                print("- ❌ segmentation not available: {}".format(segmentation))

            if not op.isfile("{}/T1toMNInonlin_1mm.nii.gz".format(t2_anat_folder)):
                print("- Creating T1 1mm registered to MNI space")
                os.system("applywarp -i {}/T1.nii.gz -r /Users/danielkreiter/fsl/data/standard/MNI152_T1_1mm.nii.gz -w {}/T1_to_MNI_nonlin_coeff.nii.gz -o {}/T1toMNInonlin_1mm.nii.gz".format(t2_anat_folder, t2_anat_folder, t2_anat_folder))

            if segmentation:
                for sequence in workset[1:]:
                    if sequence in included_set:
                        anatomical_layers += " -layers-add-anat '{}/{}_{}.nii.gz' -props-set-nickname {} -props-set-contrast AUTO".format(t2_nii_path, code, included_set[sequence], sequence)
                os.system('{}/itksnap-wt -layers-set-main "{}" -props-set-nickname {} -layers-add-seg {} -props-set-contrast AUTO' \
                      '{} -labels-set {} -o {}/set{}/{}.itksnap'.format(itksnap_path, t2_t1_nii, workset[0], segmentation, anatomical_layers, label_file, t2_workset_path, set_n, code))
            else:
                print("- ✅ No new workspace was created")
        set_n += 1


