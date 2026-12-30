import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.image as mpimg
import os
from os import listdir
import subprocess
from os.path import isfile, join
from glob import glob
import json
import nibabel as nib

# 4. Generate lesion GIFs for central vein / paramagnetic rim rating

code_file = "/Volumes/LaCie/ULTIMS/work_directory/codes.txt"
label_file = "/Volumes/LaCie/ULTIMS/labels/Labels_ULTIMS.txt"
set_basepath = "/Volumes/LaCie/ULTIMS/work_directory/workset"
nii_path = "/Volumes/LaCie/ULTIMS/work_directory/nii"
out_basepath = "/Volumes/LaCie/ULTIMS/work_directory/output"
c3d_path = "/Applications/Convert3DGUI.app/Contents/bin/c3d_affine_tool"
sets = [["T1_MPRAGE", "T2star", "T2star_MIP"], ["T1_MPRAGE", "T2star", "T2star_MIP", "FLAIR"],["T1_MPRAGE", "T2star", "T2star_MIP", "FLAIR", "T1_MPRAGE_INV1", "T1_MPRAGE_INV2", "T1_MPRAGE_T1"]]
set_n = 1

additional_arguments = {}
additional_arguments["T1_MPRAGE"] = ""
additional_arguments["FLAIR"] = "" # "-b 65 -c 85"
additional_arguments["T2star"] = "" # "-b 70 -c 95"
additional_arguments["T2star_MIP"] = ""
included_3t = {"T1_MPRAGE" : "t1_mprage_sag_p2_08-08-08", "T2star" : "SWI_Images", "T2star_MIP" : "mIP_ImagesSW", "FLAIR": "t2_3D_FLAIR_v2_1x1x1mm"}
included_7t = {"T1_MPRAGE" : "MP2RAGE_UP_nofatnavs_UNI_Images", "T1_MPRAGE_INV1" : "MP2RAGE_UP_nofatnavs_INV1", "T1_MPRAGE_INV2" : "MP2RAGE_UP_nofatnavs_INV2", "T1_MPRAGE_T1" : "MP2RAGE_UP_nofatnavs_T1_Images", "T2star" : "CLEAR-SWI_ke_gre_clear-swi0px0p3x1p2_G2", "T2star_MIP" : "CLEAR-SWI_mIP_ke_gre_clear-swi0px0p3x1p2_G2", "FLAIR" : "FLAIR_UP"}
included_94t = {"T1_MPRAGE" : "dt_a_tfl_ptx_trFOCI", "T2star" : "CLEAR-SWI_EchoCombined_ke_gre_aspire_0p3slc1p2_v2betaClearSWIbipo", "T2star_MIP" : "CLEAR-SWI_mIP_EchoCombined_ke_gre_aspire_0p3slc1p2_v2betaClearSWI"}

with open(code_file) as code_json:
    codes = json.load(code_json)
    for workset in sets:
        set_path = "{}/set{}".format(set_basepath, set_n)
        set_files = [f for f in listdir(set_path) if isfile(join(set_path, f))]
        for origin, code in codes.items():
            segmentation_file = "{}.nii.gz".format(code)
            segmentation_file_path = "{}/{}".format(set_path, segmentation_file)
            out_path = "{}/set{}".format(out_basepath, set_n)
            included_set = included_3t
            if "7T" in origin:
                included_set = included_7t
            elif "94T" in origin:
                included_set = included_94t
            if segmentation_file in set_files:
                print("{} segmentation file available".format(code))
                print("Creating cluster file")
                os.system("fsl-cluster --in={0}/{1}.nii.gz -t 1 --mm --connectivity=6 > {0}/{1}.csv".format(set_path, code))
                lesionfile = pd.read_csv("{0}/{1}.csv".format(set_path, code), sep="\t")
                for i, row in lesionfile.iterrows():
                    for contrast in workset:
                        contrast_path = "{}/{}_{}.nii.gz".format(nii_path, code, included_set[contrast])
                        ref_image_path = "{}/{}_{}.nii.gz".format(nii_path, code, included_set["T1_MPRAGE"])
                        arg_file = "{}/{}_{}.txt".format(nii_path, code, included_set[contrast])
                        transform_file = "{}/{}_{}.mat".format(nii_path, code, included_set[contrast])
                        contrast_nii = nib.load(contrast_path)
                        contrast_info = contrast_nii.header.get_zooms()
                        spec_arguments = ""
                        hidexy = "--hidex --hidey"
                        zoom = 1500
                        print("{} {}, lesion {}".format(code, included_set[contrast], i))
                        if abs(contrast_info[2] - contrast_info[1]) < 0.1:
                            hidexy = ""
                            zoom = 2400
                        if os.path.isfile(arg_file):
                            print("Argument file present")
                            with open(arg_file, 'r') as f:
                                spec_arguments = f.read().strip('\n')
                        if os.path.isfile(transform_file):
                            print("Transform file present")
                            print("Running c3d")
                            # print('{} -ref {} -src {} {} -ras2fsl -o {}_{}.trf'.format(c3d_path, ref_image_path, contrast_path, transform_file, code, included_set[contrast]))
                            subprocess.call('{} -ref {} -src {} {} -ras2fsl -o {}/{}_{}.trf'.format(c3d_path, ref_image_path, contrast_path, transform_file, nii_path, code, included_set[contrast]), shell=True)
                            print("Applying with flirt")
                            print('flirt -in {} -ref {} -applyxfm -init {}/{}_{}.trf -out {}_tmp.gz'.format(contrast_path, ref_image_path, nii_path, code, included_set[contrast], code))
                            subprocess.call('flirt -in {} -ref {} -applyxfm -init {}/{}_{}.trf -out {}/{}_tmp.gz'.format(contrast_path, ref_image_path, nii_path, code, included_set[contrast], nii_path, code), shell=True)
                            contrast_path = '{}/{}_tmp.gz'.format(nii_path, code)
                        j = 0
                        n = 5 # total images per contrast
                        while j <= n:
                            print("Contrast path: {}".format(contrast_path))
                            subprocess.call('fsleyes render -p 3 -wl {x} {y} {z} {hidexy} -sp voxel -xz {zoom} -yz {zoom} -zz {zoom} -sz 1024 1024 -of "{out_path}/out_{code}_{index}_{contrast}_{j}.png" "{contrast_path}" {arguments} {spec_arguments} -ot volume "{segmentation_file}" -ot label --lut random --outline --outlineWidth 1'\
                                    .format(x = row["COG X (mm)"], y = row["COG Y (mm)"],\
                                    z = row["COG Z (mm)"]+(j-int(n/2))*contrast_info[2], index = int(row["Cluster Index"]),\
                                    contrast = contrast, contrast_path = contrast_path,\
                                    arguments = additional_arguments[contrast], spec_arguments = spec_arguments, code = code,\
                                    segmentation_file = segmentation_file_path, out_path = out_path, j = j, hidexy = hidexy, zoom = zoom), stdout=subprocess.DEVNULL, stderr=subprocess.STDOUT, shell=True)
                            j += 1
                    quit()
