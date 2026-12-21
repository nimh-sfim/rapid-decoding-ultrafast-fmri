# makeVenousMap.sh --- produce the venous map in 3 steps
# For details, see this: Geißler et al. (2013), https://doi.org/10.3389/fnhum.2013.00474
# The script depends on func_smoothing.m and smoothn.m, which are used for smoothing the SWI data.
# smoothn.m can be downloaded from https://www.mathworks.com/matlabcentral/fileexchange/25634-smoothn
#
# The script was originally written by 
# Kenshu Koiso (k.koiso@maastrichtuniversity.nl)
# and modified by Yoichi Miyawaki (yoichi.miyawaki@uec.ac.jp)
#

# specify the path to the MATLAB executable
MATLAB=/PATH/TO/MATLAB_EXECUTABLE

for sbj in S2 S3 S6 S7 S8 S10 S12 S14; do
    rootDir=../
    sbjDir=${rootDir}processed/${sbj}/ 

    inputImg=${sbjDir}${sbj}_swi_al2mri_fs3_lpa_rigid+orig.

    unifizedImg=${sbjDir}${sbj}.SWI.unifized.clfrac04.urad18p3_al2mri_fs3_lpa_rigid+orig.

    #create unifized nonzero mask
    3dcalc -a ${unifizedImg} -expr "bool(a)" -prefix ${sbjDir}${sbj}_unifizednonzeromask

    #create opening mask (erode then dilate)
    operationSeq="-1 1"
    outputFile=${sbjDir}${sbj}_unifizednonzeromask_opening1
    opt="_opening1"

    3dmask_tool -input ${sbjDir}${sbj}_unifizednonzeromask+orig \
                -dilate_inputs ${operationSeq} \
                -prefix ${outputFile}

    #set threshold of SWI (the first threshold)
    thr=150

    #create vessel map
    3dcalc -a ${inputImg} -b ${sbjDir}${sbj}_unifizednonzeromask_opening1+orig -expr "step($thr-a)*b" -prefix ${sbjDir}${sbj}_vesselmap_thr${thr}${opt}.nii.gz

    #preparing and smoothing
    echo -e "AFNI file converted to NIFTI one"
    "$MATLAB" -nodisplay -nodesktop -nosplash -r "func_smoothing('$sbjDir','$sbj',$thr,'$opt'); quit"
    wait
    echo -e "done with smoothing"

    #final treatment: second threshold
    if [ $sbj = 'S3' ] || [ $sbj = 'S10' ] ; then
        3dcalc -a ${sbjDir}${sbj}_vesselmap_thr${thr}${opt}_smoothed.nii.gz -expr 'step(a-0.1)' -prefix ${sbjDir}${sbj}_vesselmap_thr${thr}${opt}_smoothed_final01.nii.gz
    else
        3dcalc -a ${sbjDir}${sbj}_vesselmap_thr${thr}${opt}_smoothed.nii.gz -expr 'step(a-0.15)' -prefix ${sbjDir}${sbj}_vesselmap_thr${thr}${opt}_smoothed_final015.nii.gz
    fi

    echo $sbj done

done

echo -e "Finished all subjects!"
