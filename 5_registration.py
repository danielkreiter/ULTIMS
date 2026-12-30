import numpy as np
import os
import os.path as op
from glob import glob

# 5. Run fsl anat for MNI152 registration (and run denoising for 7T MP2RAGE, if not already performed).

base_path = "/Volumes/LaCie/ULTIMS/work_directory/nii_t2"
input_folders = glob("{}/*/".format(base_path), recursive = True)


included_3t = {"T1_MPRAGE" : "t1_mprage_sag_p2_0.8-0.8-0.8_2", "T2star" : "t2_swi_tra_p2_384_1.2mm_5", "T2star_MIP" : "t2_swi_tra_p2_384_1.2mm_4", "FLAIR": "t2_3D_FLAIR_v2_1x1x1mm_3"}
included_7t = {"T1_MPRAGE" : "MP2RAGE_UP_nofatnavs_6", "T1_MPRAGE_INV1" : "MP2RAGE_UP_nofatnavs_3", "T1_MPRAGE_INV2" : "MP2RAGE_UP_nofatnavs_4", "T1_MPRAGE_T1" : "MP2RAGE_UP_nofatnavs_5", "T2star" : "ke_gre_clear-swi0px0p3x1p2_G2_13", "T2star_MIP" : "ke_gre_clear-swi0px0p3x1p2_G2_12", "FLAIR" : "FLAIR_UP_14"}
included_94t = {"T1_MPRAGE" : "dt_a_tfl_ptx_trFOCI", "T2star" : "ke_gre_aspire_0p3slc1p2_v2betaClearSWIbipo_80V_t2s", "T2star_MIP" : "ke_gre_aspire_0p3slc1p2_v2betaClearSWIbipo_80V_mip"}
t1s = [included_3t["T1_MPRAGE"], included_7t["T1_MPRAGE"], included_94t["T1_MPRAGE"]]
#t1s =["dt_a_tfl_ptx_trFOCI", "t1_mprage_sag_p2_08-08-08", "MP2RAGE_UP_nofatnavs_UNI_Images"] for t1
directory = os.fsencode(base_path)

for file in os.listdir(directory):
    filename = os.fsdecode(file)
    for t1_name in t1s:
        if filename.endswith("{}.nii.gz".format(t1_name)) and not filename.startswith("."):
            print("{}/{}".format(base_path, filename))
            code = filename.split('_')[0]
            anat_folder = "{}/{}.anat".format(base_path, filename.split(".nii.gz")[0])
            anat_folder_denoised = "{}/{}_MP2RAGE_UP_denoised.anat".format(base_path, code)
            print("Checking if {} exists".format(anat_folder))
            if op.isdir(anat_folder) or op.isdir(anat_folder_denoised):
                print("Exists... skipping...")
                continue
            else:
                print("Doing...")
                if t1_name == "MP2RAGE_UP_nofatnavs_6": # MP2RAGE_UP_nofatnavs_UNI_Images for t1
                    print("7T MP2RAGE, denoise UNI images")
                    inv1 = "{}/{}_MP2RAGE_UP_nofatnavs_3.nii.gz".format(base_path, code) # MP2RAGE_UP_nofatnavs_INV1.nii.gz for t1
                    inv2 = "{}/{}_MP2RAGE_UP_nofatnavs_4.nii.gz".format(base_path, code) # MP2RAGE_UP_nofatnavs_INV2.nii.gz for t1
                    denoised = "{}/{}_MP2RAGE_UP_denoised.nii.gz".format(base_path, code)
                    os.system("python3 helper/mp2rage_genUniDen.py {}/{} {} {} {}".format(base_path, filename, inv1, inv2, denoised))
                    os.system("fsl_anat -i {}".format(denoised))
                else:
                    os.system("fsl_anat -i {}/{}".format(base_path, filename))
