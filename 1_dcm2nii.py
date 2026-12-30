import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.image as mpimg
import os
import os.path as op
import nibabel as nib
import uuid
from glob import glob
import json

base_path = "work_directory"
timepoint = "T1"
nii_folder = "nii_t1"
codes_files = "codes_t2.txt" # File where patient/scan session UUIDs are stored

# 1. Convert all DICOMS to NIFTI, and code and shuffle the subjects
# Uses https://github.com/rordenlab/dcm2niix
image_folders = glob("work_directory/source_images/{}/*/".format(timepoint), recursive = True)
subjects = [os.path.basename(os.path.normpath(path)) for path in image_folders]
codes = {}
fieldstrengths = ['3T', '7T', '94T']

 # Iterate over all subject folders
for subject in subjects:
    # Iterate over each field strength folder for a subject
    for fieldstrength in fieldstrengths:
        # Generate a code for the subject
        code = str(uuid.uuid4())
        print("Patient {}, {}, {}".format(subject, code, fieldstrength))
        # Store the code
        codes["{}_{}".format(subject, fieldstrength)] = code

        # Run dcm2niix
        print("dcm2niix -f {0}_%p_%s -z y -o {1}/{4} {1}/source_images/T2/{2}/{3}".format(code, base_path, subject, fieldstrength, nii_folder))
        os.system("dcm2niix -f {0}_%p_%s -z y -o {1}/{4} {1}/source_images/T2/{2}/{3} ".format(code, base_path, subject, fieldstrength, nii_folder))

with open("{}".format(codes_files), "w") as fp:
    json.dump(codes, fp)



