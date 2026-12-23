# Make materials for Figure 7

## REQUIREMENTS:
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
5. `${EXPDIR}/decode/decodeLatencyGroup.py` should be run for all subjects.
6. `${EXPDIR}/HRF/compHRFLatencyGroup.py` should be run for all subjects.
7. Output files are stored in the `hdf5/`, `npz/`, and `pdf/` subdirectories according to their file formats.
8. All notebooks should be executed from top to bottom in Jupyter Notebook.

## PROCEDURE: 
1. Run `decode_HRF_crosscorr_latencyGroupSplit.ipynb`       
    Output files:
    - `compHRF_categoryAvr_ccHistProb_allSbj_validCC_postTrialNorm_mPeakCenter_latencyEvenSplit.hdf5`       
        DataFrame storing probability distribution of cross-correlation lags between decoding and category-averaged HRF for each subject and each latency group.
    - `compHRF_categoryAvr_ccHistVars_allSbj_validCC_postTrialNorm_mPeakCenter_latencyEvenSplit.hdf5`       
        DataFrame storing summary of cross-correlation lags between decoding and category-averaged HRF for each subject and each latency group.
    - `compHRF_categoryAvr_ccHistVars_allSbj_validCC_postTrialNorm_mPeakCenter_latencyEvenSplit.npz`        
        Summary of probability distribution of cross-correlation lag averaged across subjects for each latency group.
    - `compHRF_categoryAvr_ccHistProb_allSbj_validCC_postTrialNorm_mPeakCenter_latencyEvenSplit_probOverlay_allSbj_latGroup[0,1,2,3].pdf`       
        Figure showing the probability distributions of cross-correlation lags between decoding and category-averaged HRF time courses for individual subjects and their group mean for each latency group (Figure 7A).
    - `compHRF_categoryAvr_ccHistLagMean_allSbj_validCC_postTrialNorm_mPeakCenter_latencyEvenSplit_sbjMeanSwarm_latGroup[0,1,2,3].pdf`      
        Figure showing the distribution of the mean cross-correlation lag for each subject and for each latency group (Figure 7B).
