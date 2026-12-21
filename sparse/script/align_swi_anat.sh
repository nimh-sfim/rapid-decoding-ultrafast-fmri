# align_swi_anat.sh --- align SWI to T1 anatomical MRI
#
# This script was originally written by 
# Kenshu Koiso (k.koiso@maastrichtuniversity.nl)
# Yoichi Miyawaki (yoichi.miyawaki@uec.ac.jp)
#

rootDir=../

for sbj in S2 S3 S6 S7 S8 S10 S12 S14; do

    inputImg=${sbj}_swi.nii.gz
    baseImg=anat_final.${sbj}_main+orig.

    mkdir -p ${rootDir}processed/${sbj}

    # mask the T1 mri
    3dAutomask -prefix ${rootDir}processed/${sbj}/mri_am -dilate 5 -clfrac 0.35 ${rootDir}anat_aligned/${sbj}/${baseImg}

    # get the maximum value from the T1 dataset
    max=`3dBrickStat -max ${rootDir}anat_aligned/${sbj}/${baseImg}`

    # invert values in the dataset 0-max -> max-0
    3dcalc \
        -a ${rootDir}anat_aligned/${sbj}/${baseImg} \
        -b ${rootDir}processed/${sbj}/mri_am+orig. \
        -expr "step(b)*($max-a)" \
        -prefix ${rootDir}processed/${sbj}/mri_rev

    # unifize SWI
    unifizedImg=${sbj}.SWI.unifized.clfrac04.urad18p3
    3dUnifize \
        -overwrite \
        -clfrac 0.4 \
        -Urad 18.3 \
        -input ${rootDir}swi_org/${sbj}/${inputImg} \
        -prefix ${rootDir}processed/${sbj}/${unifizedImg} 

    # align T1 and SWI
    (
        cd ${rootDir}processed/${sbj} || exit 1

        # following path is relative to processed/${sbj}

        align_epi_anat.py \
            -overwrite \
            -dset1 ./mri_rev+orig \
            -dset2 ../../processed/${sbj}/${unifizedImg}+orig \
            -dset2to1 \
            -child_dset2 ../../swi_org/${sbj}/${inputImg} \
            -dset1_strip None \
            -dset2_strip None \
            -cost lpa \
            -suffix _al2mri_fs3_lpa_rigid \
            -giant_move \
            -rigid_body \
            -feature_size 3.0
    )

done
