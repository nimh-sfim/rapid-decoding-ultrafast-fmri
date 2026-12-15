#!/usr/bin/env bash
#
# dumpSignalAnatROImaskIndvGM.sh
#	Define masks for bilateral V1 (Glasser) and extract fMRI signal values corresponding to the masked voxels  
#	Files to be created: 
#		1) Glasser's atlas and individual cortical gray matter are combined and its intersection is output (*anat_roi{1,1001}.nii)
#		2) Dump statistical values of functional localizer session within the mask voxels as text file (*statIdx14_anat_roi{1,1001}.dat)
#		3) Dump fMRI signal values for each run of main session within the mask voxels as text file (*MNI_Glasser_HCP_indvGM_roiMask{1,1001}.dat)
#
# written by Yoichi Miyawaki (yoichi.miyawaki@uec.ac.jp)


sbjID=S7 # subject ID for main data
sbjFlocID=S7 # subject ID for functional localizer data
sbjAnatID=S7 # subject ID for anatomical data
statDir=../${sbjFlocID}_flocIntScr.results # directory where the statistical data of functional localizer session is stored

statData=stats.${sbjFlocID}_flocIntScr_REML+orig # file name of the statistical data of functional localizer session.
statList='14' # specifies subbrick index that defines the statistical values

statMaskSuffix=tstat_atlasMasked_indvGM
anatMaskSuffix=MNI_Glasser_HCP_indvGM

roiMaskDir=.
roiMaskData=MNI_Glasser_INVWARP_to_${sbjID}_epiBase_statResol+orig
gmMaskIndvData=${sbjAnatID}_ribbon_WARP_to_${sbjID}_epiBase_statResol+orig
roiMaskList='1 1001' # primary visual bilateral

targetDir=../${sbjID}_main.results
targetList=`echo pb03.${sbjID}_main.r{01..10}.volreg+orig` # should be adjusted according to the number of runs

saveDir=.


for statIdx in ${statList}; do
    statVal=${statData}'['${statIdx}']'

    for roiMaskIdx in ${roiMaskList}; do
    
		# Dump base name
        dumpStatBase=${statData%+*}_${statMaskSuffix}_statIdx${statIdx}_anat_roi${roiMaskIdx}

        # Calculate and output mask
        3dcalc \
            -a ${roiMaskDir}/${roiMaskData} -b ${roiMaskDir}/${gmMaskIndvData} -expr "b * equals(a,${roiMaskIdx})" \
            -prefix ${saveDir}/${dumpStatBase}.nii

		# Dump statistical values as text file
        3dmaskdump \
        	-index -xyz \
        	-mask ${saveDir}/${dumpStatBase}.nii \
        	-o ${saveDir}/${dumpStatBase}.dat \
        	${statDir}/${statVal}

		# Dump fMRI signal values as text file
		for targetFile in ${targetList}; do

            dumpSignal=${targetFile%+*}.${anatMaskSuffix}_roiMask${roiMaskIdx}.dat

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
