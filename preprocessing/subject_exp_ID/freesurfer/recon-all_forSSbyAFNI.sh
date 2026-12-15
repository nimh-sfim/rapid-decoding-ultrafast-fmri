#!/bin/bash
#
# Perform FreeSurfer 'recon-all' to extract cortical gray matter mask
#   - Subject directory is set as the current directory by '-sd .' option
#   - This code assumes the input anatomical data is skull-stripped by AFNI sswarper
#
# written by Yoichi Miyawaki (yoichi.miyawaki@uec.ac.jp)


targetFile=anatSS.S7.nii
sbjDir=S7

recon-all -i ${targetFile} -s ${sbjDir} -autorecon1 -noskullstrip -sd .
cp ${sbjDir}/mri/T1.mgz ${sbjDir}/mri/brainmask.mgz
recon-all -s ${sbjDir} -autorecon2 -autorecon3 -sd .
