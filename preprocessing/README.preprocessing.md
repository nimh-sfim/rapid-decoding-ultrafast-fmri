# How to run preprocessing steps

## REQUIREMENTS:
1. In the following documentation and scripts, `${subject_exp_ID}` is assumed to follow the naming convention `S1`, `S2`, `S3`, ..., `S14`. If you download the dataset from OpenNeuro, subject IDs are represented as `sub-001`, `sub-002`, ... It may be convenient to rename the subject directories to `S1`, `S2`, ...
2. `${EXPDIR}` serves as the root directory for the following analyses, and subject directories should be placed under `${EXPDIR}/preprocessing`. Thus, the path to each subject directory should be `${EXPDIR}/preprocessing/${subject_exp_ID}`. Other directories and files required for subsequent processing steps, such as `${EXPDIR}/decode`, `${EXPDIR}/HRF`, and `${EXPDIR}/analysis`, should be placed directly under `${EXPDIR}`. These directories will be used in later analysis steps. Use the provided `subject_exp_ID` directory as a template for each subject directory.
3. All paths specified in this `README.preprocessing.md` file are relative to the subject directory, i.e., `${EXPDIR}/preprocessing/${subject_exp_ID}/`.
4. In the following scripts, replace the placeholder `subject_exp_ID` with the actual subject ID (e.g., S1) wherever it appears.
5. The provided scripts use `S7` as a representative example. Modify the subject IDs and other subject-specific parameters as appropriate.

## PROCEDURE: 
## Skull stripping
1. Put the T1 anatomical data under `sswarp` directory. You can rename the directory as you like (if you modify other corresponding parts accordingly).
2. Move to the directory and run `afni_sswarp.sh`. This script performs skull-stripping of the corresponding anatomical data.
3. The quality of skull stripping may be data-dependent and in some cases the quality may be insufficient. In such cases, try using alternative software, such as FreeSurfer, or a combination of different software tools to obtain satisfactory results.

## Generate physiological signal regressors
1. Place all cardiac and respiratory data in `physiol/dat/`.
2. Move to `physiol` directory
3. File names should follow the naming conventions `${subject_exp_ID}_${expCond}${runID}_pulseoxy.dat` for cardiac data and `${subject_exp_ID}_${expCond}${runID}_respiratory.dat` for respiratory data. Both files should contain a single column of text data representing the cardiac or respiratory signal, respectively. `${runID}` is assumed to be a zero-padded three-digit number (e.g., `001`, `002`, ..., `010`). If you download the physiological data from OpenNeuro, they are stored as TSV files. ${expCond} is `mainInt` for the decoding session and `flocIntScr` for the functional localizer session.
4. Open `makeRicorRegs.sh` in a text editor. This script contains commands that run `retrots_apply.sh`, which in turn calls `RetroTS.py`. Check the fourth argument passed to `retrots_apply.sh` to ensure that it specifies the correct slice timing information. The values in the provided script are examples and should be replaced with the appropriate values for each functional run. The slice timing information can be obtained from the JSON files corresponding to each functional dataset. The first argument specifies the current directory, the second specifies the input filename prefix for the cardiac and respiratory signals in the `dat` directory, and the third specifies the prefix for the output filenames.
5. Run `makeRicorRegs.sh`. This will generate a set of 1D regressor files in the `1D` directory for each functional run.

## Put the data in the designated directory
1. Put all functional data in the `func` directory.
2. Make sure the functional data files are named `${subject_exp_ID}_mainInt${runID}.nii.gz` for the decoding session and `${subject_exp_ID}_flocIntScr${runID}.nii.gz` for the functional localizer session.

## Run the preprocessing script for decoding session
1. Move to `preproc` directory.
2. Run `preproc_main_a2e.sh` to generate an AFNI script named `${subject_exp_ID}_main.proc` using `afni_proc.py`.
3. Run `${subject_exp_ID}_main.proc`, which is an executable shell script. It generates motion-corrected functional datasets and the skull-stripped anatomical data coregistered to the functional dataset.
4. If the quality of the alignment is insufficient, try using various options such as `-giant_move`.

## Put the stimulus time course information in the designated directory
1. Place the stimulus timing information for the functional localizer session in the `stimLoc` directory. In this study, we used two 1D files: `intact_320s.1D` and `scrambled_320s.1D`. These files contain stimulus timing information relative to the beginning of the run. Because visual stimuli were already presented during the first 8 s of each run, although the corresponding fMRI volumes are discarded, we first generate regressors for the full run duration (320 s) using the stimulus timing information in these files and then remove the first 8 s of each regressor. This procedure produces 312-s regressors whose lengths match the number of retained fMRI volumes. To generate these regressors, move to the `stimLoc` directory and run `makeRegressor.sh`. This script generates two 1D files (`stim_intact_regressor_312s_dmUBLOCKn20.1D` and `stim_scramble_regressor_312s_dmUBLOCKn20.1D`), which can be used as regressors in the subsequent preprocessing step.

## Run the preprocessing script for functional localizer session
1. Move to `preproc` directory.
2. Run `preproc_flocIntScr_a2e.sh` to generate an AFNI script named `${subject_exp_ID}_flocIntScr.proc` using afni_proc.py
3. Run ${subject_exp_ID}_flocIntScr.proc, which is an executable shell script. 
It generates motion-corrected functional datasets that are coregistered to the skull-stripped anatomical data, which have already been coregistered to the functional images of the decoding session. Physiological noise removal, spatial smoothing, scaling, and linear regression are performed to generate an activation map for the functional localizer session.

## Run FreeSurfer 'recon-all' to extract cortical gray matter mask
1. Move to `freesurfer` directory
2. Copy anatomical data skull-stripped by AFNI sswarper under `freesurfer`. Alternatively, you can create a symbolic link to the anatomical data.
3. Run `recon-all_forSSbyAFNI.sh` after modifying `${targetFile}` and `${sbjDir}` according to the anatomical data name and subject ID.

## Inverse warping of Glasser's atlas to individual brain coregistered to functional data
1. Move to `invWarp` directory
2. Run `transGlasser.sh` after modifying `${sbjID}` and `${sbjAnatID}` according to subject ID for main data and subject ID for anatomical data.

## Linear transformation of individual cortical gray matter mask to individual brain coregistered to functional data
1. Move to `invWarp` directory
2. Copy `freesurfer/${sbjID}/mri/ribbon.mgz`, which is the output of FreeSurfer recon-all, under `invWarp`. Symbolic link to the ribbon.mgz can work as well.
3. Run `mri_convert` to convert `ribbon.mgz` to `ribbon.nii`, which is the input for `transCorticalRibbon.sh`
4. Run `transCorticalRibbon.sh` after modifying `${sbjID}` and `${sbjAnatID}` according to subject ID for main data and subject ID for anatomical data.

## Define statistically thresholded masks based on the functional localizer within cortical gray matter
1. Move to `roiMaskDumped` directory
2. Run `dumpStatClusterMaskCorticalRibbon.sh` after modifying `${sbjID}`, `${sbjFlocID}`, and `${sbjAnatID}` according to subject ID for main data, functional localizer data, and anatomical data. 

## Define statistically thresholded masks based on the functional localizer within Glasser's atlas regions
1. Move to `roiMaskDumped` directory
2. Run `dumpStatClusterMaskGlasser.sh` after modifying `${sbjID}` and `${sbjFlocID}` according to subject ID for main data, functional localizer data, and anatomical data. 

## fMRI signal extraction for each region of interest (ROI)
1. Move to `roiMaskDumped` directory
2. Run `dumpSignalStatROImaskIndvGM.sh` to extract fMRI signal values within the masks corresponding to higher visual cortex (object-category responsive areas). Modify `${sbjID}`, `${sbjFlocID}`, and `${targetList}` according to subject ID for main data and functional localizer data, and run numbers.
3. Run `dumpSignalAnatROImaskIndvGM.sh` to extract fMRI signal values within the masks corresponding to anatomically defined bilateral V1. Modify `${sbjID}`, `${sbjFlocID}`, `${sbjAnatID}`, and `${targetList}` according to subject ID for main data, functional localizer data and anatomical data, and run numbers.

## Prepare the stimulus event information
1. Place the stimulus event information for the main decoding session in the `stimMain` directory. All the necessary information is provided in TSV files in the OpenNeuro repository. However, `makeDataset.py`, which is to be run in the next step, requires the stimulus event information in MAT files. Therefore, you need to convert the TSV files to MAT files using the variable names expected by `makeDataset.py`.

## Make dataset for main analyses
1. Move to `dataset` directory
2. Run `makeDataset.py` after modifying the corresponding parts according to subject ID for main data, functional localizer data, and run numbers for decoding session. The script generates a pandas DataFrame containing fMRI signal values and stimulus event information for each trial, which is used for the main analyses, along with JSON files containing parameter information. The DataFrame and JSON files are saved in the `dataset/mask_intact_vs_scramble_tstat_onesided_p0001_clusterNN1vx40_GlasserMasked/` directory. The directory name reflects the default parameters used for mask definition.

## Prepare datasets for subsequent analyses
For each subject, copy the `dataset` directory generated in the previous step from `${EXPDIR}/preprocessing/${subject_exp_ID}/` to `${EXPDIR}/preprocessed/${subject_exp_ID}/`. Alternatively, you can create a symbolic link to the `dataset` directory. The resulting directory structure is used in the subsequent analyses.
