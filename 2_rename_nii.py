import os
import os.path as op
import uuid
from glob import glob
import json

nii_path = "nii_t1"

# 2. Format Nifti file names
for file in os.listdir(nii_path):
    if file.endswith(".json"):
        with open(os.path.join(nii_path, file)) as json_file:
            nii_json = json.load(json_file)
            echo = False
            if "EchoNumber" in nii_json.keys():
                echo = True
            print(nii_json["SeriesDescription"], echo)
            base = os.path.splitext(file)[0] # .replace('.', '')
            acq_id = base.split('_')[0]
            if not echo and not nii_json["SeriesDescription"] == "localizer":
                os.system("mv {}/{}.nii.gz {}/{}_{}.nii.gz".format(nii_path, base, nii_path, acq_id, nii_json["SeriesDescription"].replace(' ', '_').replace('.', '').replace('(', '').replace(')', '')))

