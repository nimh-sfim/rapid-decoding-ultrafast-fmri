# Make materials for Supplementary Figure 5

REQUIREMENTS:
1. All paths in this document are relative to `${EXPDIR}`.
2. Preprocessed data files (HDF5 and JSON format) should be stored in:
    ```
    ${EXPDIR}/preprocessed/${subject_exp_ID}/dataset/mask_intact_vs_scramble_tstat_onesided_p0001_clusterNN1vx40_GlasserMasked/
    ```
    (the name "mask_intact_vs_scramble_tstat_onesided_p0001_clusterNN1vx40_GlasserMasked" depends on your parameter setup)
3. `libRapidDecode` that contains custom subroutines should be placed as
    ```
    ${EXPDIR}/libRapidDecode
    ```
4. In the codes, `${subject_exp_ID}` is supposed to follow the 'S'+subject ID convention as
S1, S2, S3, ..., S14. If you download the test data from OpenNeuro, the subject name is represented as sub-001, sub-002,... These might be better to be renamed as S1, S2, ...
5. `${EXPDIR}/decode/decodeSub8way.py` should be run for all subjects.
6. `${EXPDIR}/decode/decodeSub8way.py` with label shuffling should be run for all subjects.
7. `${EXPDIR}/HRF/compHRFSub8way.py` should be run for all subjects.
8. `detectDecodingOnset.ipynb` should be run beforehand to compare decoding onsets between superordinate and subordinate levels (see `README.Figure3.md`).
9. Output files are stored in the `hdf5/`, `npz/`, and `pdf/` subdirectories according to their file formats.
10. All notebooks should be executed from top to bottom in Jupyter Notebook.
11. The notebook `detectDecodingOnset_sub8way.ipynb` uses parallel file loading with 24 workers (`nWorkers = 24`). Adjust `nWorkers` according to your computing environment.

PROCEDURE: 
1. Run `decodeSub8way.ipynb`        
    Output files:       
    - `decode_sbjAll_postTrialNorm_sub8way.hdf5`        
        DataFrames storing individual subordinate-level decoding results.
    - `decode_sbjMean_postTrialNorm_sub8way.npz`        
        Summary of the time course of subordinate-level decoding results.
    - `decode_sbjMean_postTrialNorm_sub8way.pdf`        
        Figure showing subordinate-level decoding results.

2. Run `decode_HRF_compare_sub8way.ipynb`       
    Output files:       
    - `compHRF_['tr' + one of eight subordinate categories]_timecourse_sbjAll_postTrialNorm_ccValid_mPeakCenter_sub8way.hdf5`       
        DataFrames storing individual HRF results for each subordinate category.
    - `compHRF_['tr' + one of eight subordinate categories]_timecourse_sbjMean_postTrialNorm_ccValid_mPeakCenter_sub8way.npz`       
        Summary of the time course of HRF averaged across subjects for each subordinate category.
    - `compHRF_['tr' + one of eight subordinate categories]_timecourse_sbjMean_postTrialNorm_ccValid_mPeakCenter_sub8way.pdf`       
        Figure showing the HRF averaged across subjects for each subordinate category.
    - `decode_HRF_compare_postTrialNorm_ccValid_mPeakCenter_sub8way.pdf`        
        Figure comparing the time courses of decoding accuracy and HRFs averaged across participants (Supplementary Figure 5A).

3. Run `detectDecodingOnset_sub8way.ipynb`      
    Output files:       
    - `decodeOnset_max_cmass_postTrialNorm_sub8way.hdf5`        
        DataFrame storing individual subordinate-level decoding onset and peak results.
    - `decodeOnset_max_cmass_postTrialNorm_sub8way.pdf`     
        Figure showing decoding onset for subordinate-level decoding.
    - `decodeOnset_compare_super_sub8way.pdf`       
        Comparison of superordinate-level and subordinate-level decoding onset (Supplementary Figure 5B).


4. Run `decodeCalcEffSize_sub8way.ipynb`        
    Output file:        
    - `Cohens_d_timecourse_with_CI_sub8way.pdf`         
        Time course of effect size (Cohen's d) with 95% confidence intervals for subordinate-level decoding (Supplementary Figure 5C).

