Code repository for "Multiple sclerosis lesion characterization on ultra-high-field MRI: Exploratory study comparing 9.4, 7 and 3 Tesla"

## Citation

...

## Stages

1. Convert DICOMs to Nifti using [dcm2niix](https://github.com/rordenlab/dcm2niix)
2. Renaming Nifti files before further processing
3. Prepare workspaces for ITK-SNAP for lesion segmentation removing subject and field strength information.
4. Generate GIFs for every lesion and contrast on every field strength for central vein / paramagnetic rim rating.
5. Register MPRAGE sequences to MNI152 using `fsl anat`.
6. Register lesion segmentation masks tot MNI152, smoothen lesion segmentation masks, determine cluster.
7. Classify lesion locations by using masks for white, grey matter, the juxtacortical region and cerebellum / brain stem.
8. Generate lesion difference maps cross-sectionally between field strengths and longitudinally within a field strength. Generate lesion overview images and lesion difference GIFs.

## Dependencies

* [ITK-SNAP](https://www.itksnap.org/) and [Convert3D](https://www.itksnap.org/pmwiki/pmwiki.php?n=Convert3D.Convert3D)
* `fsl-cluster`, `fsl-anat`, `flirt` are used from the FMRIB Software Library (FSL)
* [dcm2niix](https://github.com/rordenlab/dcm2niix)
* FFMPEG for generating lesion GIFs
* For MP2RAGE background denoising, the used script can be found here: [https://github.com/khanlab/mp2rage_genUniDen](https://github.com/khanlab/mp2rage_genUniDen)
