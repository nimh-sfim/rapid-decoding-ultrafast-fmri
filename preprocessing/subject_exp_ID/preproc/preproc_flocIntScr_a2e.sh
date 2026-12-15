#!/usr/bin/env bash
# processing block designed data, generating activity map

#
# preproc_flocIntScr_a2e.sh
#
# Preprocessing fMRI signals for functional localizer session
#   generates a script performing 
#       - Despike
#       - Physiological artifact removal
#       - Within-session alignment
#       - Coregistration of functional images to the anatomical image that is already aligned to the functional images of the decoding session
#       - Spatial smoothing
#       - Masking
#       - Scaling
#       - Regression using stimulus regressor files
#   using afni_proc.py
#
# This script was written by Yoichi Miyawaki (yoichi.miyawaki@uec.ac.jp) based on Yuhui Chai's example.
#

# Prefix as subject exp ID
sbjPrefix=S7

# Subject directory name
sbjDir=..

# Name of functional localizer session
expCond=flocIntScr  # 'flocIntScr' represents functional localizer session

# Name for decoding session
baseCond=main       # 'main' represents decoding session

# Exp prefix
expPrefix=${sbjPrefix}_${expCond}

# Base prefix
basePrefix=${sbjPrefix}_${baseCond}

# Number of functional volumes to discard at the beginning of the time series 
disVols=64 # 8 s/ 0.125 s/TR

# Max motion (in mm) limit between successive TRs 
motionLimit=0.3

# Outlier threshold
outlierLimit=0.1

# Functional data set
epiDsets=${sbjDir}/func/${sbjPrefix}_flocIntScr001.nii.gz

# Directory name for anatomical data set relative to sbjDir
anatDir=${sbjDir}/${basePrefix}.results

# File name of anatomical data
anatFile=anat_final.${basePrefix}+orig

# Directory name for stimulus information relative to sbjDir
stimDir=${sbjDir}/stimLoc

# Directory name for physiological noise regressor data set relative to sbjDir
ricorDir=${sbjDir}/physiol/1D

# Physiological noise regressor data set
ricorFile=${sbjPrefix}_flocIntScr001.slibase.1D

# Volreg target file
masterEpi=${sbjDir}/${basePrefix}.results/vr_base_min_outlier+orig

# Number of computation threads
nThreads=4

# Directory name for generated script relative to sbjDir
scriptDir=preproc

# Script file
scriptFile=${sbjDir}/${scriptDir}/${expPrefix}.proc

# If the structure and functional data have ambiguous space definition (like q-form = 2?), set AFNI_NIFTI_VIEW=orig
#export AFNI_NIFTI_VIEW=orig

# Run afni_proc.py to create a single subject processing script
afni_proc.py -subj_id ${expPrefix}                                  \
        -out_dir ${sbjDir}/${expPrefix}.results                     \
        -script ${scriptFile} -scr_overwrite                        \
        -blocks despike ricor align volreg blur mask scale regress  \
        -copy_anat ${anatDir}/${anatFile}                           \
        -anat_has_skull no                                          \
        -tcat_remove_first_trs ${disVols}                           \
        -ricor_regs_nfirst ${disVols}                               \
        -ricor_regs ${ricorDir}/${ricorFile}                        \
        -ricor_regress_method across-runs                           \
        -dsets ${epiDsets}                                          \
		-align_opts_aea -cost lpc+ZZ -giant_move            \
		-volreg_align_e2a                                   \
        -volreg_align_to MIN_OUTLIER                                \
        -volreg_warp_master ${masterEpi}                            \
        -volreg_compute_tsnr yes                                    \
        -blur_size 6.0                                              \
        -regress_stim_types file file                               \
        -regress_stim_times                                         \
            ${stimDir}/stim_intact_regressor_312s_dmUBLOCKn20.1D    \
            ${stimDir}/stim_scramble_regressor_312s_dmUBLOCKn20.1D  \
        -regress_stim_labels                                        \
            intact scramble                                         \
        -regress_basis_multi                                        \
            'NONE' 'NONE'                                           \
        -regress_censor_motion ${motionLimit}                       \
        -regress_censor_outliers ${outlierLimit}                    \
        -regress_opts_3dD                                           \
            -jobs ${nThreads}                                       \
            -gltsym 'SYM: intact'                                   \
            -glt_label 1 intact_only                                \
            -gltsym 'SYM: scramble'                                 \
            -glt_label 2 scramble_only                              \
            -gltsym 'SYM: intact -scramble'                         \
            -glt_label 3 intact_vs_scramble                         \
            -gltsym 'SYM: scramble -intact'                         \
            -glt_label 4 scramble_vs_intact                         \
        -regress_reml_exec                                          \
        -regress_make_ideal_sum sum_ideal.1D                        \
        -regress_est_blur_epits                                     \
        -regress_est_blur_errts                                     \
        -regress_make_cbucket yes                                   \
        -html_review_style pythonic 

# end

