import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.image as mpimg
import os
import os.path as op
import nibabel as nib
import uuid
from glob import glob
import json

# 3. Prepare ITK SNAP workspaces for lesions segmentation (for timepoint 1)

code_file = "work_directory/codes.txt"
label_file = "ITKSNAP_labels_ULTIMS_bin.txt"
nii_path = "work_directory/nii"
workset_path = "work_directory/workset"
itksnap_path = "/Applications/ITK-SNAP.app/Contents/bin"

included_3t = {"T1_MPRAGE" : "t1_mprage_sag_p2_08-08-08", "T2star" : "SWI_Images", "T2star_MIP" : "mIP_ImagesSW", "FLAIR": "t2_3D_FLAIR_v2_1x1x1mm"}
included_7t = {"T1_MPRAGE" : "MP2RAGE_UP_nofatnavs_UNI_Images", "T1_MPRAGE_INV1" : "MP2RAGE_UP_nofatnavs_INV1", "T1_MPRAGE_INV2" : "MP2RAGE_UP_nofatnavs_INV2", "T1_MPRAGE_T1" : "MP2RAGE_UP_nofatnavs_T1_Images", "T2star" : "CLEAR-SWI_ke_gre_clear-swi0px0p3x1p2_G2", "T2star_MIP" : "CLEAR-SWI_mIP_ke_gre_clear-swi0px0p3x1p2_G2", "FLAIR" : "FLAIR_UP"}
included_94t = {"T1_MPRAGE" : "dt_a_tfl_ptx_trFOCI", "T2star" : "CLEAR-SWI_EchoCombined_ke_gre_aspire_0p3slc1p2_v2betaClearSWIbipo", "T2star_MIP" : "CLEAR-SWI_mIP_EchoCombined_ke_gre_aspire_0p3slc1p2_v2betaClearSWI"}

sets = [["T1_MPRAGE", "T2star", "T2star_MIP"], ["T1_MPRAGE", "T2star", "T2star_MIP", "FLAIR"],["T1_MPRAGE", "T2star", "T2star_MIP", "FLAIR", "T1_MPRAGE_INV1", "T1_MPRAGE_INV2", "T1_MPRAGE_T1"]]
set_n = 1

with open(code_file) as code_json:
    codes = json.load(code_json)
    for workset in sets:
        for origin, code in codes.items():
            included_set = included_3t
            if "7T" in origin:
                included_set = included_7t
            elif "94T" in origin:
                included_set = included_94t
            anatomical_layers = ""
            for sequence in workset[1:]:
                if sequence in included_set:
                    anatomical_layers += " -layers-add-anat '{}/{}_{}.nii.gz' -props-set-nickname {} -props-set-contrast AUTO".format(nii_path, code, included_set[sequence], sequence)
            os.system('{}/itksnap-wt -layers-set-main "{}/{}_{}.nii.gz" -props-set-nickname {} -props-set-contrast AUTO' \
                  '{} -labels-set {} -o {}/set{}/{}.itksnap'.format(itksnap_path, nii_path, code, included_set[workset[0]], workset[0], anatomical_layers, label_file, workset_path, set_n, code))
        set_n += 1


