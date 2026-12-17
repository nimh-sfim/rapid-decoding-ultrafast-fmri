# Make materials for Supplementary Figure 3

REQUIREMENTS:
1. All paths are relative to `${EXPDIR}` directory.
2. Preprocessing files for each subject should be stored in `${EXPDIR}/preprocessing/${subject_exp_ID}/`
3. In the codes, `${subject_exp_ID}` is supposed to follow the 'S'+subject ID convention as S1, S2, S3, ..., S14. If you download the test data from OpenNeuro, the subject name is represented as sub-001, sub-002,... These might be better to be renamed as S1, S2, ...

PROCEDURE: 
1. Move to the `${EXPDIR}/mapImg` directory.
2. Run the following command:
    ```
    bash makeFlocStatMask.sh
    ```
    Output files in the `${EXPDIR}/mapImg/flocStatMask`:
    - `${subject_exp_ID}_flocStatMask.[axi, cor, sag].png`      
        Voxels with the 400 highest t-values within the functionally defined HVC ROI overlaid on anatomical images in axial, coronal, and sagittal views, respectively.
    - `${subject_exp_ID}_selectedVoxelIndex.dat`        
        Selected voxel indices and the corresponding t-values.      

    NOTE: Additional intermediate files are generated and retained during the creation of the `flocStatMask` images. These files can be used to understand how the final images were generated. You can delete them if they are no longer needed.



