#!/usr/bin/env bash
# 
# makeFlocImg.sh
#       Draw statistical t-maps on an anatomical image for each subject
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

    flocDir=${sbjID}_flocIntScr.results
    mapDir=flocImg

    mkdir -p "${targetDir}/${mapDir}"

    ulayImg=${sbjDir}/${flocDir}/anat_final.${sbjID}_flocIntScr+orig
    olayImg=${sbjDir}/${flocDir}/stats.${sbjID}_flocIntScr_REML+orig

    prefixStr=${targetDir}/${mapDir}/${sbjID}_stat_tval_flocIntScr_alphaThrs_gturbo_o7
    pbarFile=${targetDir}/${mapDir}/${sbjID}_stat_tval_flocIntScr_pbar_alphaThrs_gturbo_o7.png

    @chauffeur_afni                       \
        -ulay  ${ulayImg}               \
        -olay  ${olayImg}               \
        -set_subbricks -1 14 14 \
        -thr_olay_p2stat 0.001            \
        -thr_olay_pside  1sided          \
        -pbar_posonly \
        -prefix   ${prefixStr}                \
        -save_ftype PNG \
        -clusterize "-NN 1 -clust_nvox 40 -mask_from_hdr" \
        -set_xhairs OFF \
        -cbar GoogleTurbo                      \
        -opacity 7 \
        -pbar_saveim ${pbarFile} \
        -set_dicom_xyz $(3dinfo -dc3 ${olayImg}) \
        -montx 9 -monty 1                 \
        -delta_slices -1 -1 7 \
        -label_mode 0 \
        -olay_alpha Yes \
        -olay_boxed Yes \
        -do_clean

done





