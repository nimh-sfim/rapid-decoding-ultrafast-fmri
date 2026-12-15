#!/usr/bin/env bash
#
#	transCorticalRibbon.sh
# 		Applying linear transformation of cortical gray matter mask to coregistered functional data
#
# 20190304: the script was written by Yoichi Miyawaki (yoichi.miyawaki@uec.ac.jp)

sbjID=S7
sbjAnatID=S7

sswarpDir=../sswarp
anat2epiDir=../${sbjID}_main.results
saveDir=.

affineMatA2E=${anat2epiDir}/anatSS.${sbjAnatID}_al_keep_mat.aff12.1D
sourceFile=ribbon.nii # file name for cortical ribbon 
sourceMaskFile=ribbon_bilateral_GM.nii # file name for selected cortical gray matter mask 
masterFile=${sswarpDir}/anatSS.${sbjAnatID}.nii

sourceFileBaseName=${sourceFile%.*}
sourceFileBaseName=${sourceFileBaseName//./_}
prefix=${sbjAnatID}_${sourceFileBaseName}_WARP_to_${sbjID}_epiBase.nii

# Selecting bilateral gray matter ROIs (LH gray 3, RH gray 42) 
# and applying linear transformation to the functional data space
3dcalc 										\
	-a ${saveDir}/${sourceFile}				\
	-expr 'amongst(a,3,42)' 				\
	-prefix ${saveDir}/${sourceMaskFile}

3dAllineate 								\
	-1Dmatrix_apply ${affineMatA2E}			\
	-prefix ${saveDir}/${prefix}			\
	-source ${saveDir}/${sourceMaskFile}	\
	-master ${masterFile}					\
	-final NN

#end
