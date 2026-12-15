#!/usr/bin/env bash
#
#	transGlasser.sh
# 		Applying inverse warping of Glasser's atlas to individual brain coregistered to functional data
#
# 20190304: the script was written by Yoichi Miyawaki (yoichi.miyawaki@uec.ac.jp)

sbjID=S7
sbjAnatID=S7

sswarpDir=../sswarp
anat2epiDir=../${sbjID}_main.results
saveDir=.

affineMatA2E=${anat2epiDir}/anatSS.${sbjAnatID}_al_keep_mat.aff12.1D
affineMatSS=${sswarpDir}/anatQQ.${sbjAnatID}.aff12.1D
nonlinearMat=${sswarpDir}/anatQQ.${sbjAnatID}_WARP.nii
sourceFile=$AFNI_HOME/abin/MNI_Glasser_HCP_v1.0.nii.gz
masterFile=${sswarpDir}/anatSS.${sbjAnatID}.nii
prefix=${saveDir}/MNI_Glasser_INVWARP_to_${sbjID}_epiBase.nii

3dNwarpApply \
        -nwarp "${affineMatA2E} INV(${affineMatSS}) INV(${nonlinearMat})" \
	-ainterp NN	\
	-short \
	-source ${sourceFile}	\
	-master ${masterFile} 	\
	-prefix ${prefix}

#end


# NOTE:
# For the 3dNwarpApply options,
# the following transformation order
#
#   -iwarp \
#   -nwarp "${nonlinearMat} ${affineMatSS} INV(${affineMatA2E})" \
#
# sometimes produces a warning such as "failed to converge".
# This is because inversion of the concatenated transformation
# can sometimes become unstable.
# Therefore, it is generally better to invert each transformation
# separately with INV(...) and then combine them afterward, so that
# the overall transformation chain proceeds as intended.
# Therefore, here we use the following mathematically equivalent transformation:
#
#   -nwarp "${affineMatA2E} INV(${affineMatSS}) INV(${nonlinearMat})" \
