#!/usr/bin/env bash
#
# dumpSignalStatROImaskIndvGM.sh
#	Define masks for HVC ROI (object-category responsive areas) and extract fMRI signal values corresponding to the masked voxels  
#	Files to be created: 
#		1) Statistically significant voxel mask for functional localizer session (*tstat_p0001_onesided_atlasMasked_indvGM_statIdx14_roi{1,2}.nii)
#		2) Dump statistical values of functional localizer session within the mask voxels as text file (*tstat_p0001_onesided_atlasMasked_indvGM_statIdx14_roi{1,2}.dat)
#		3) Dump fMRI signal values for each run of main session within the mask voxels as text file (*tstat_p0001_onesided_atlasMasked_indvGM_statIdx14_roiMask{1,2}.dat)
#
# written by Yoichi Miyawaki (yoichi.miyawaki@uec.ac.jp)

sbjID=S7 # subject ID for main data
sbjFlocID=S7 # subject ID for functional localizer data
statDir=../${sbjFlocID}_flocIntScr.results # directory where the statistical data of functional localizer session is stored

statData=stats.${sbjFlocID}_flocIntScr_REML+orig #file name of the statistical data of functional localizer session.
statList='14' # specifies subbrick index that defines the statistical values

roiMaskDir=.
roiMaskSuffix=tstat_p0001_onesided_atlasMasked_indvGM
roiMaskData=${statData%+*}_${roiMaskSuffix}+orig
roiMaskList='1 2'

targetDir=../${sbjID}_main.results
targetList=`echo pb03.${sbjID}_main.r{01..10}.volreg+orig` # should be adjusted according to the number of runs

saveDir=.


for statIdx in ${statList}; do
    statVal=${statData}'['${statIdx}']'

    for roiMaskIdx in ${roiMaskList}; do

		# Dump base name
        dumpStatBase=${statData%+*}_${roiMaskSuffix}_statIdx${statIdx}_roi${roiMaskIdx}

        # calculate and output 
        3dcalc \
            -a ${roiMaskDir}/${roiMaskData} -expr "equals(a,${roiMaskIdx})" \
            -prefix ${saveDir}/${dumpStatBase}.nii

		# Dump statistical values as text file
        3dmaskdump \
        	-index -xyz \
        	-mask ${saveDir}/${dumpStatBase}.nii \
        	-o ${saveDir}/${dumpStatBase}.dat \
        	${statDir}/${statVal}

		# Dump fMRI signal values as text file
		for targetFile in ${targetList}; do
            
            dumpSignal=${targetFile%+*}.${roiMaskSuffix}_statIdx${statIdx}_roiMask${roiMaskIdx}.dat

			3dmaskdump \
				-index -xyz \
				-mask ${saveDir}/${dumpStatBase}.nii \
				-o ${saveDir}/${dumpSignal} \
				${targetDir}/${targetFile}
		done

        echo -e "\n"
    done
done

# end
