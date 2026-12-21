# convertVmap2SLRgrid.sh --- compute SLR voxel selection ratios and resample the venous map to the functional data grid
#
# The script was originally written by 
# Kenshu Koiso (k.koiso@maastrichtuniversity.nl)
# and modified by Yoichi Miyawaki (yoichi.miyawaki@uec.ac.jp)
#

for sbj in S2 S3 S6 S7 S8 S10 S12 S14; do
    swipath=../processed/${sbj}/
    SLRVoxpath=../results_sparse/${sbj}/result.thrs1p/mask_intact_vs_scramble_tstat_onesided_p0001_clusterNN1vx40_GlasserMasked/decode_indvGM/HVC/voxel.top400/super.runmeanNorm/

    thr1='150'
    if [ $sbj = 'S3' ] || [ $sbj = 'S10' ] ; then
        thr2='01'
    else
        thr2='015'
    fi

    # compute SLR selected ratio (over runs)
    if [ $sbj = 'S2' ] || [ $sbj = 'S6' ] || [ $sbj = 'S10' ]; then
        3dcalc -overwrite -prefix ${SLRVoxpath}${sbj}_chosenvoxel_SLR_SelectedRatio_S1_runmean_maskOpening1.nii.gz \
        -a ${SLRVoxpath}${sbj}_chosenvoxel_SLR_0.nii.gz -b ${SLRVoxpath}${sbj}_chosenvoxel_SLR_1.nii.gz \
        -c ${SLRVoxpath}${sbj}_chosenvoxel_SLR_2.nii.gz -d ${SLRVoxpath}${sbj}_chosenvoxel_SLR_3.nii.gz \
        -e ${SLRVoxpath}${sbj}_chosenvoxel_SLR_4.nii.gz -f ${SLRVoxpath}${sbj}_chosenvoxel_SLR_5.nii.gz \
        -g ${SLRVoxpath}${sbj}_chosenvoxel_SLR_6.nii.gz -h ${SLRVoxpath}${sbj}_chosenvoxel_SLR_7.nii.gz \
        -i ${SLRVoxpath}${sbj}_chosenvoxel_SLR_8.nii.gz \
        -expr '(a+b+c+d+e+f+g+h+i)/9'
    elif [ $sbj = 'S3' ] || [ $sbj = 'S7' ] || [ $sbj = 'S8' ] || [ $sbj = 'S12' ] || [ $sbj = 'S14' ]; then
        3dcalc -overwrite -prefix ${SLRVoxpath}${sbj}_chosenvoxel_SLR_SelectedRatio_S1_runmean_maskOpening1.nii.gz \
        -a ${SLRVoxpath}${sbj}_chosenvoxel_SLR_0.nii.gz -b ${SLRVoxpath}${sbj}_chosenvoxel_SLR_1.nii.gz \
        -c ${SLRVoxpath}${sbj}_chosenvoxel_SLR_2.nii.gz -d ${SLRVoxpath}${sbj}_chosenvoxel_SLR_3.nii.gz \
        -e ${SLRVoxpath}${sbj}_chosenvoxel_SLR_4.nii.gz -f ${SLRVoxpath}${sbj}_chosenvoxel_SLR_5.nii.gz \
        -g ${SLRVoxpath}${sbj}_chosenvoxel_SLR_6.nii.gz -h ${SLRVoxpath}${sbj}_chosenvoxel_SLR_7.nii.gz \
        -i ${SLRVoxpath}${sbj}_chosenvoxel_SLR_8.nii.gz -j ${SLRVoxpath}${sbj}_chosenvoxel_SLR_9.nii.gz \
        -expr '(a+b+c+d+e+f+g+h+i+j)/10'
    else
        echo "Error: Subject $sbj is not recognized."
        exit 1
    fi

    # resample vmap into func resolution
    3dfractionize -overwrite -template ${SLRVoxpath}${sbj}_chosenvoxel_SLR_SelectedRatio_S1_runmean_maskOpening1.nii.gz \
    -input ${swipath}${sbj}_vesselmap_thr${thr1}_opening1_smoothed_final${thr2}.nii.gz \
    -prefix ${swipath}${sbj}_venousratio_thr${thr1}_${thr2}_SLRGrid_runmean_maskOpening1.nii.gz

done
