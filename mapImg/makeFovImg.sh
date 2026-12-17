#!/usr/bin/env bash
# 
# makeFovImg.sh
#       Draw regions of field-of-view (FOV) on an anatomical image for each subject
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

# NOTE: Subject IDs and subject directory names may differ in some cases, so this script handles them separately.

rootDir=../ # Set this to your EXPDIR path (the parent directory of 'preprocessing').
preprocDir=${rootDir}/preprocessing
targetDir=${rootDir}/mapImg

# exit if length of two lists are different
if [ ${#sbjDirList[@]}  -ne ${#sbjList[@]} ]; then
    echo "Error: sbjDirList and sbjList have different length"
    exit 1
else
    nSbj=${#sbjDirList[@]}
fi

for idx in "${!sbjDirList[@]}"; do
    echo "${sbjDirList[idx]} is processed..."

    sbjID=${sbjList[idx]}
    sbjDir=${preprocDir}/${sbjDirList[idx]}

    fovDir=${sbjID}_main.results
    mapDir=fovImg

    mkdir -p "${targetDir}/${mapDir}"

    ulayImg=${sbjDir}/${fovDir}/anat_final.${sbjID}_main+orig
    olayImgSrc=${sbjDir}/${fovDir}/TSNR.vreg.r01.${sbjID}_main+orig
    olayImgTmp=${targetDir}/${mapDir}/tmp_fovmask+orig
    olayImgBin=${targetDir}/${mapDir}/${sbjID}_fovmask+orig
    prefixStr=${targetDir}/${mapDir}/${sbjID}_fovmask

    3dTcat ${olayImgSrc}[0] -prefix ${olayImgTmp} -overwrite
    3dcalc -a ${olayImgTmp} -expr 'step(a)' -prefix ${olayImgBin} -overwrite

    @chauffeur_afni                       \
        -ulay  ${ulayImg}               \
        -olay  ${olayImgBin}               \
        -cbar Reds_and_Blues_Inv                      \
        -prefix   ${prefixStr}                \
        -save_ftype PNG \
        -set_dicom_xyz $(3dinfo -dc3 ${olayImgTmp}) \
        -pbar_posonly \
        -montx 1 -monty 1 \
        -opacity 4 \
        -set_xhairs OFF \
        -label_mode 0 \
        -do_clean

    rm -f ${olayImgTmp}*
done







