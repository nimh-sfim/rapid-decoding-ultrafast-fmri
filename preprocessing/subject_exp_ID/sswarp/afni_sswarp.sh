#!/bin/bash
#
# afni_sswarp.sh
#
# Skull stripping using AFNI @SSwarper
#  - Place an anatomical image named ${subject_exp_ID}_struct_defaced.nii.gz in the same directory.
#
# This script was written by Yoichi Miyawaki (yoichi.miyawaki@uec.ac.jp)
#

topDir=.
structOrgDir=${topDir}
subj=S7
structFile=${subj}_struct_defaced.nii.gz

sswarpDir=${topDir}
structTemplate=MNI152_2009_template_SSW.nii.gz 

@SSwarper \
     -input ${structOrgDir}/${structFile} \
     -base ${structTemplate} \
     -subid ${subj} \
     -odir ${sswarpDir}
