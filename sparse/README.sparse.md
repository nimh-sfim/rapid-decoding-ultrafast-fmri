# Sparse decoding analysis

## REQUIREMENTS:
1. All paths in this document are relative to `${EXPDIR}`.
2. Preprocessed data files (HDF5 and JSON format) should be stored in:
    ```
    ${EXPDIR}/preprocessed/${subject_exp_ID}/dataset/mask_intact_vs_scramble_tstat_onesided_p0001_clusterNN1vx40_GlasserMasked/
    ```
    (the name "mask_intact_vs_scramble_tstat_onesided_p0001_clusterNN1vx40_GlasserMasked" depends on your parameter setup)
3. `libRapidDecode` that contains custom subroutines should be placed as
    ```
    ${EXPDIR}/libRapidDecode
    ```
4. In the codes, `${subject_exp_ID}` is supposed to follow the 'S'+subject ID convention as S1, S2, S3, ..., S14. If you download the test data from OpenNeuro, the subject name is represented as sub-001, sub-002,... These might be better to be renamed as S1, S2, ... Sparse decoding analyses were performed for S2, S3, S6, S7, S8, S10, S12, and S14, for whom SWI data were acquired.
5. One representative preprocessed functional image (e.g., `pb03.${subject_exp_ID}_flocIntScr.r01.volreg.nii.gz`; the file name would change according to the preprocessing steps you apply) should be placed as
    ```
    ${EXPDIR}/sparse/preprocessed_grid/${subject_exp_ID}/pb03.${subject_exp_ID}_flocIntScr.r01.volreg.nii.gz
    ```
    This file is used as a reference to obtain the affine transformation when saving the voxel selection maps as NIfTI files. The reference image should be in the same spatial coordinate system and voxel grid as the functional images used for decoding.
6. T1 anatomical images should be placed in AFNI format as
    ```
    ${EXPDIR}/sparse/anat_aligned/${subject_exp_ID}/anat_final.${subject_exp_ID}_main+orig.[BRIK, HEAD]
    ```
    The anatomical images should be spatially aligned to the functional images used for decoding. If the file name or format differs, modify `align_swi_anat.sh` accordingly.
7. SWI images should be placed as
    ```
    ${EXPDIR}/sparse/swi_org/${subject_exp_ID}/${subject_exp_ID}_swi.nii.gz
    ```
    If the file name differs, modify it accordingly in `align_swi_anat.sh`.
8. The `smoothn.m` function should be downloaded from [MATLAB Central](https://www.mathworks.com/matlabcentral/fileexchange/25634-smoothn) and placed in `${EXPDIR}/sparse/script/`.
9. Adjust the path to the MATLAB executable in `makeVenousMap.sh` according to your computing environment.


## PROCEDURE:
## Sparse decoding of superordinate-level object categories
NOTE: In the paper, we refer to this decoding as "animal vs. vehicle".
In the code, we follow the ImageNet naming convention and refer to it
as "mammal vs. vehicle" decoding.
The "mammal" category contains four subordinate-level categories:
"male", "female", "toy poodle", and "Siberian husky".
The "vehicle" category contains four subordinate-level categories:
"jeep", "sports car", "airliner", and "fighter".

1. Move to `${EXPDIR}/sparse/script` directory.
2. Run the following command:
   ```
   python decodeSparse.py -sbjDir ${subject_exp_ID} -sbj ${subject_exp_ID}
   ```
3. The time-resolved decoding results will be saved under `${EXPDIR}/sparse/results_sparse/${subject_exp_ID}/result.thrsXp`, where X depends on the threshold for voxel outlier removal. The subdirectory structure depends on the parameter settings. With the default settings, the results will be saved in: 
    ```
    ${EXPDIR}/sparse/results_sparse/${subject_exp_ID}/result.thrs1p/mask_intact_vs_scramble_tstat_onesided_p0001_clusterNN1vx40_GlasserMasked/decode_indvGM/HVC/voxel.top400/super.runmeanNorm/
    ```
    This directory contains the following two files:
    ```
    ${subject_exp_ID}_trMammal_vs_trVehicle_nVolWin3both_winAvrtAvr.pdf
    ${subject_exp_ID}_trMammal_vs_trVehicle_nVolWin3both_winAvrtAvr.npz
    ```
    The file names may vary depending on the parameter settings.
    The PDF file shows the time course of decoding accuracy,
    and the NPZ file contains the corresponding numerical results.

    This directory also contains voxel selection maps:
    ```
    ${subject_exp_ID}_chosenvoxel_SLR_${CV_fold_index}.nii.gz
    ```
    These files contain time-resolved binary maps of voxels selected by the sparse decoder in each CV fold.

## Align SWI to preprocessed anatomical images
1. Move to `${EXPDIR}/sparse/script` directory.
2. Run `sh align_swi_anat.sh`
3. The original SWI image spatially aligned to the corresponding T1 anatomical image will be saved in `${EXPDIR}/sparse/processed/${subject_exp_ID}/`.

## Detect venous areas in SWI using thresholding and spatial smoothing
1. Move to `${EXPDIR}/sparse/script` directory.
2. Run `sh makeVenousMap.sh`
3. Venous maps will be saved in `${EXPDIR}/sparse/processed/${subject_exp_ID}/`. The threshold value may need to be adjusted for each subject. In our dataset, the first threshold was set to 150 for all subjects, and the second threshold was set to 0.10 for S3 and S10 and 0.15 for the other subjects.

## Compute voxel selection rates and resample venous maps to the functional image grid
1. Move to `${EXPDIR}/sparse/script` directory
2. Run `sh convertVmap2SLRgrid.sh`
3. Voxel-wise selection rate maps across CV folds will be saved in the sparse decoding result directory such as: 
    ```
    ${EXPDIR}/sparse/results_sparse/${subject_exp_ID}/result.thrs1p/mask_intact_vs_scramble_tstat_onesided_p0001_clusterNN1vx40_GlasserMasked/decode_indvGM/HVC/voxel.top400/super.runmeanNorm/
    ```
    described above. Maps of the fraction of each functional voxel's volume occupied by the binary venous mask will be saved in `${EXPDIR}/sparse/processed/${subject_exp_ID}/`.

## Summarize decoding performance and venous voxel selection rates
1. Move to `${EXPDIR}/sparse/script` directory
2. Run `python summarizeResult.py`
3. The results will be saved in `${EXPDIR}/sparse/swiSummary/`.

   The following CSV files contain individual subjects' time courses:
   - `scoreMatAll.csv`: Decoding accuracy.
   - `venousRatioMatAll.csv`: Venous voxel selection rate before z-scoring.
   - `chosenVoxelNumMatAll.csv`: Number of voxels selected in at least 50% of CV folds.

   The following PDF files show the group-level results:
   - `decodingScore_allsbj.pdf`: Time course of decoding accuracy.
   - `venousRatio_allsbj.pdf`: Time course of z-scored venous voxel selection rates.
   - `scatterCorrelation_allsbj.pdf`: Scatter plot of the group-averaged time courses of decoding accuracy and z-scored venous voxel selection rates.

   Additional CSV and PDF files are generated for diagnostic purposes.