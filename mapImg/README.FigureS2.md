# Make materials for Supplementary Figure 2

REQUIREMENTS:
1. All paths are relative to `${EXPDIR}` directory.
2. Preprocessing files for each subject should be stored in `${EXPDIR}/preprocessing/${subject_exp_ID}/`
3. In the codes, `${subject_exp_ID}` is supposed to follow the 'S'+subject ID convention as S1, S2, S3, ..., S14. If you download the test data from OpenNeuro, the subject name is represented as sub-001, sub-002,... These might be better to be renamed as S1, S2, ...

PROCEDURE: 
1. Move to the `${EXPDIR}/mapImg` directory.
2. Run the following command:
    ```
    bash makeFlocImg.sh
    ```
    Output files in the `${EXPDIR}/mapImg/flocImg`:
    - `${subject_exp_ID}_stat_tval_flocIntScr_alphaThrs_gturbo_o7.[axi, cor, sag].png`  
        Pseudocolored t-value maps (alpha-thresholded for voxels below the threshold value) overlaid on anatomical images in axial, coronal, and sagittal views, respectively.
    - `${subject_exp_ID}_stat_tval_flocIntScr_alphaThrs_gturbo_o7_clust_rep.txt`    
        Statistical cluster report.
    - `${subject_exp_ID}_stat_tval_flocIntScr_alphaThrs_gturbo_o7_clust_cmd.txt`        
        Statistical cluster command log.
    - `${subject_exp_ID}_stat_tval_flocIntScr_pbar_alphaThrs_gturbo_o7.png`     
        Colorbar image.
    - `${subject_exp_ID}_stat_tval_flocIntScr_pbar_alphaThrs_gturbo_o7.txt`     
        Colorbar information in text format.
    - `${subject_exp_ID}_stat_tval_flocIntScr_pbar_alphaThrs_gturbo_o7.json`    
        Colorbar information in JSON format.


