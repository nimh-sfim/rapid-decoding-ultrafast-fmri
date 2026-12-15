#!/usr/bin/env bash
#
# preproc_main_a2e.sh
#
# Preprocessing fMRI signals for decoding session
#   generates a script performing 
#       - Despike
#       - Physiological artifact removal
#       - Within-session alignment
#       - Coregistration of an anatomical image to a functional image
#   using afni_proc.py
#
# This script was written by Yoichi Miyawaki (yoichi.miyawaki@uec.ac.jp) based on Yuhui Chai's example.
#

# Prefix as subject exp ID
sbjPrefix=S7

# Subject directory name
sbjDir=..

echo ${sbjDir}

# Session name
expCond=main   # 'main' represents decoding session

# Result directory prefix
expPrefix=${sbjPrefix}_${expCond}

# Result directory name
resultDir=${sbjDir}/${expPrefix}.results 

# Number of functional volumes to discard at the beginning of each run 
disVols=64 # 8 s/TR (= 0.125 s)

# Directory name for functional data set relative to the subject directory
funcDir=func

# Functional data set (runs). The following example includes run001 to run010 (10 runs)
epiDsets=`echo ${sbjDir}/${funcDir}/${sbjPrefix}_mainInt{001..010}.nii.gz`

# Directory name for anatomical data set relative to the subject directory
anatDir=sswarp

# Anatomical data set (should be skull-stripped)
anatDset=${sbjDir}/${anatDir}/anatSS.${sbjPrefix}.nii

# Directory name for physiological noise regressor data set relative to the subject directory
ricorDir=physiol/1D

# Physiological noise regressor data set
ricorFile=`echo ${sbjDir}/${ricorDir}/${sbjPrefix}_mainInt{001..010}.slibase.1D`

# Number of computation threads
nThreads=4

# Directory name for generated script relative to the subject directory
scriptDir=preproc

# Script file
scriptFile=${sbjDir}/${scriptDir}/${expPrefix}.proc

# If the structure and functional data have ambiguous space definition (like q-form = 2?), set AFNI_NIFTI_VIEW=orig
# export AFNI_NIFTI_VIEW=orig

# If you want to avoid overwriting script when running this script again, comment out -scr_overwrite

# Run afni_proc.py to create a single subject preprocessing script
afni_proc.py -subj_id ${expPrefix}                              \
        -out_dir ${resultDir}                                   \
        -script ${scriptFile} -scr_overwrite                    \
        -blocks despike ricor align volreg                      \
        -copy_anat ${anatDset}                                  \
        -anat_has_skull no                                      \
        -tcat_remove_first_trs ${disVols}                       \
        -ricor_regs_nfirst ${disVols}                           \
        -ricor_regs ${ricorFile}                                \
        -ricor_regress_method across-runs                       \
        -dsets ${epiDsets}                                      \
        -align_opts_aea -cost lpc+ZZ -master_anat SOURCE        \
        -volreg_align_to MIN_OUTLIER                            \
        -volreg_compute_tsnr yes                                \
        -html_review_style pythonic 

# end

