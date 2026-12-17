# Make materials for Supplementary Figure 1

REQUIREMENTS:
1. All paths are relative to `${EXPDIR}` directory.
2. Preprocessing files for each subject should be stored in `${EXPDIR}/preprocessing/${subject_exp_ID}/`
3. In the codes, `${subject_exp_ID}` is supposed to follow the 'S'+subject ID convention as
S1, S2, S3, ..., S14. If you download the test data from OpenNeuro, the subject name is represented as sub-001, sub-002,... These might be better to be renamed as S1, S2, ...

PROCEDURE: 
1. Move to the `${EXPDIR}/mapImg` directory.
2. Run the following command:
    ```
    bash makeFovImg.sh
    ```
    Output files in the `${EXPDIR}/mapImg/fovImg`:
    - `${subject_exp_ID}_fovmask.[axi, cor, sag].png`   
        Red FOV masks overlaid on anatomical images in axial, coronal, and sagittal views, respectively
    - `${subject_exp_ID}_fovmask+orig.[BRIK.gz, HEAD]`  
        FOV mask data in AFNI format.        

