#!/usr/bin/env bash
# 
# makeFlocStatMask.sh
#       Generate mask images showing the voxels selected for decoding
#
# written by Yoichi Miyawaki (yoichi.miyawaki@uec.ac.jp)

# define data list
sbjDirList=(
    "S1"
    "S2"
    "S3"
    "S5"
    "S6"
    "S7"
    "S8"
    "S9"
    "S10"
    "S11"
    "S12"
    "S13"
    "S14"
)

sbjList=(
    "S1"
    "S2"
    "S3"
    "S5"
    "S6"
    "S7"
    "S8"
    "S9"
    "S10"
    "S11"
    "S12"
    "S13"
    "S14"
)


sbjAnatList=(
    "S1"
    "S2"
    "S3"
    "S5"
    "S6"
    "S7"
    "S8"
    "S9"
    "S10"
    "S11"
    "S12"
    "S13"
    "S14"
)
# NOTE: Subject IDs, subject directory names, and subject anatomy data's ID may differ in some cases, so this script handles them separately.

rootDir=../ # Set this to your EXPDIR path (the parent directory of 'preprocessing').
preprocDir=${rootDir}/preprocessing
targetDir=${rootDir}/mapImg
mapDir=flocStatMask

# exit if length of two lists are different
if [ ${#sbjDirList[@]}  -ne ${#sbjList[@]} ]; then
    echo "Error: sbjDirList and sbjList have different length"
    exit 1
else
    nSbj=${#sbjDirList[@]}
fi

# threshold for fractionize
clipThrs=0.5

statID=14 # intact - scramble contrast
statThrsID=14
NNmode=1
clustSize=40
thrsPvalHighList="0.001"

# criteria to include decoder
nVoxelThrs=400

for idx in "${!sbjDirList[@]}"; do
    echo "${sbjDirList[idx]} is processed..."

	sbjID=${sbjList[idx]}
	sbjAnatID=${sbjAnatList[idx]}
        sbjDir=${preprocDir}/${sbjDirList[idx]}

        flocDir=${sbjID}_flocIntScr.results
	statData=${sbjDir}/${flocDir}/stats.${sbjID}_flocIntScr_REML+orig  # this should be safe to specify AFNI format

	atlasMaskDir=${sbjDir}/invWarp

	statData2=${targetDir}/${mapDir}/${statData##*/}

	mkdir -p "${targetDir}/${mapDir}"

	surfaceMask=${atlasMaskDir}/${sbjAnatID}_ribbon_WARP_to_${sbjID}_epiBase.nii
	surfaceMaskResampled=${surfaceMask%.*}_statResol+orig

	for thrsPvalHigh in ${thrsPvalHighList}; do

		#
		# individual surface masked stat value extraction
		#
		surfaceMaskPrefix=${statData2%+*}_tstat_p${thrsPvalHigh//./}_onesided_atlasMasked_indvGM+orig
		surfaceMaskPrefixSelectedClustMask=${statData2%+*}_tstat_p${thrsPvalHigh//./}_onesided_atlasMasked_indvGM_selectedClustMask+orig
		surfaceMaskPrefixSelectedClustMaskData=${statData2%+*}_tstat_p${thrsPvalHigh//./}_onesided_atlasMasked_indvGM_selectedClustMaskData+orig
		surfaceMaskPrefixSelectedClustMaskDataRank=${statData2%+*}_tstat_p${thrsPvalHigh//./}_onesided_atlasMasked_indvGM_selectedClustMaskDataRank+orig
		surfaceMaskPrefixSelectedClustMaskDataRankMask=${statData2%+*}_tstat_p${thrsPvalHigh//./}_onesided_atlasMasked_indvGM_selectedClustMaskDataRankMask+orig

		3dfractionize \
			-template ${statData} \
			-input ${surfaceMask} \
			-clip ${clipThrs} \
			-preserve \
			-prefix ${surfaceMaskResampled} \
			-overwrite

		3dClusterize 						\
			-1Dformat 						\
			-inset ${statData} 				\
			-idat ${statID} 				\
			-ithr ${statThrsID} 			\
			-NN ${NNmode} 					\
			-clust_nvox ${clustSize} 		\
			-pref_map ${surfaceMaskPrefix} 		\
			-mask ${surfaceMaskResampled}		\
			-1sided RIGHT_TAIL p=${thrsPvalHigh} \
			-overwrite						\
			> ${surfaceMaskPrefix}.log

		3dcalc \
			-overwrite \
			-a ${surfaceMaskPrefix} \
			-expr "amongst(a,1,2)" \
			-prefix ${surfaceMaskPrefixSelectedClustMask}

		statVal=${statData}'['${statID}']'

		### CAUTION: output is casted to data type of data 'a'
		### so if mask is short and input is float, input should come first and mask should come second
		### or explicitly use -datum option
		3dcalc \
			-overwrite \
			-a ${statData}'['${statID}']' \
			-b ${surfaceMaskPrefixSelectedClustMask} \
			-expr 'a*step(b)' \
			-prefix ${surfaceMaskPrefixSelectedClustMaskData}

		nCandidateVoxel=$(3dBrickStat -count -non-zero ${surfaceMaskPrefixSelectedClustMask})
		printf '\n=== number of candidate voxels: %s ===\n\n' "${nCandidateVoxel}"

		if [ "${nCandidateVoxel}" -lt "${nVoxelThrs}" ]; then
		    echo "ERROR: only ${nCandidateVoxel} candidate voxels (required: ${nVoxelThrs})"
		    exit 1
		fi

		3dRankizer \
			-overwrite \
			-mask ${surfaceMaskPrefixSelectedClustMask} \
			-prefix ${surfaceMaskPrefixSelectedClustMaskDataRank} \
			${surfaceMaskPrefixSelectedClustMaskData}
		
		max_value=$(3dBrickStat -max ${surfaceMaskPrefixSelectedClustMaskDataRank})
		min_value=$(echo ${max_value}-${nVoxelThrs}+1 | bc -l)
		if [ "${min_value}" -lt 1 ]; then
			min_value=1
		fi

		echo "Ranking: ${max_value} - ${min_value}"

		3dcalc \
			-overwrite \
			-a ${surfaceMaskPrefixSelectedClustMaskDataRank} \
			-expr "within(a, ${min_value}, ${max_value})" \
			-prefix ${surfaceMaskPrefixSelectedClustMaskDataRankMask}

		# QC
		nSelectedMaskVoxel=$(3dBrickStat -count -non-zero ${surfaceMaskPrefixSelectedClustMaskDataRankMask})
		if [ "${nSelectedMaskVoxel}" -gt "${nVoxelThrs}" ]; then
			echo "ERROR: number of selected voxel is ${nSelectedMaskVoxel}. It is larger than criteria!!!!!!"
		elif [ "${nSelectedMaskVoxel}" -ne "${nVoxelThrs}" ]; then
		    echo "ERROR: number of selected voxels is ${nSelectedMaskVoxel}, expected ${nVoxelThrs}"
		else
			echo "number of selected voxel is ${nSelectedMaskVoxel}"
			echo "it seems OK"
		fi

		maskCheck=${surfaceMaskPrefixSelectedClustMaskDataRankMask}

		# to check index and stat values of selected voxels
		3dmaskdump -mask "${surfaceMaskPrefixSelectedClustMaskDataRankMask}" \
			-index -noijk "${statData}[${statID}]" \
			> "${targetDir}/${mapDir}/${sbjID}_selectedVoxelIndex.dat"

		ulayImg=${sbjDir}/${flocDir}/anat_final.${sbjID}_main+orig
		olayImg=${surfaceMaskPrefixSelectedClustMaskDataRankMask}
		prefixStr=${targetDir}/${mapDir}/${sbjID}_flocStatMask

		@chauffeur_afni                       \
			-ulay  ${ulayImg}               \
			-olay  ${olayImg}               \
			-cbar Reds_and_Blues_Inv                      \
			-prefix   ${prefixStr}                \
			-save_ftype PNG \
			-set_dicom_xyz $(3dinfo -dc3 ${olayImg}) \
			-pbar_posonly \
			-montx 9 -monty 1 \
			-delta_slices -1 -1 7 \
			-opacity 9 \
			-set_xhairs OFF \
			-label_mode 0 \
			-do_clean

	done
done

#end
