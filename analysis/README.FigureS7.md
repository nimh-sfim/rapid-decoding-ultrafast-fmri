# Make materials for Supplementary Figure 7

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
5. `${EXPDIR}/decode/decodeSplitHalf.py` should be run for all subjects, separately for odd and even runs.
6. `${EXPDIR}/decode/decodeSplitHalf.py` with label shuffling should be run for all subjects, separately for odd and even runs.
7. `${EXPDIR}/HRF/compHRFSplitHalf.py` should be run for all subjects, separately for odd and even runs.
8. `${EXPDIR}/decode/decode.py` should be run for all subjects using full runs.
9. `detectDecodingOnset.ipynb` should be run beforehand (see `README.Figure3.md`).
10. Output files are stored in the `hdf5/`, `npz/`, and `pdf/` subdirectories according to their file formats.
11. All notebooks should be executed from top to bottom in Jupyter Notebook.
12. The notebooks `detectDecodingOnset_oddRun.ipynb` and `detectDecodingOnset_evenRun.ipynb` use parallel file loading with 24 workers (`nWorkers = 24`). Adjust `nWorkers` according to your computing environment.


PROCEDURE: 
1. Run `detectDecodingOnset_[oddRun, evenRun].ipynb`        
    Output files:       
    - `decodeOnset_max_cmass_postTrialNorm_[oddRun, evenRun].hdf5`      
        DataFrame storing individual decoding onset and peak results for odd or even runs.

2. Run `decodeSplitHalf.ipynb`      
    Output files:       
    - `decode_sbjAll_postTrialNorm_splitHalf_compare.hdf5`      
        DataFrames storing individual decoding results for odd, even, and full runs.
    - `decode_sbjMean_postTrialNorm_splitHalf_compare_even_odd_full_run.npz`        
        Summary of decoding time courses for odd, even, and full runs.
    - `decode_sbjMean_postTrialNorm_splitHalf_compare_even_odd_full_run.pdf`        
        Comparison of decoding time courses between odd, even, and full runs (Supplementary Figure 7A).
    - `decode_sbjMean_postTrialNorm_splitHalf_compare_peakAccuracy.pdf`     
        Comparison of peak decoding accuracy between odd, even, and full runs (Supplementary Figure 7B).

3. Run `decode_HRF_crosscorr_splitHalf_[oddRun, evenRun].ipynb`     
    Output files:       
    - `compHRF_[trMammal, trVehicle]_ccHistProb_allSbj_validCC_postTrialNorm_mPeakCenter_[oddRun, evenRun].hdf5`        
        DataFrame storing individual probability distributions of cross-correlation lags between decoding and HRF time courses.
    - `compHRF_[trMammal, trVehicle]_ccHistVars_allSbj_validCC_postTrialNorm_mPeakCenter_[oddRun, evenRun].npz`     
        Summary of probability distributions of cross-correlation lags between decoding and HRF time courses.
    - `compHRF_[trMammal, trVehicle]_ccHistProb_allSbj_validCC_postTrialNorm_mPeakCenter_[oddRun, evenRun]_probOverlay_allSbj.pdf`              
        Probability distributions of cross-correlation lags between decoding and HRF time courses (Supplementary Figure 7C).
    - `compHRF_[trMammal, trVehicle]_ccHistLagMean_allSbj_validCC_postTrialNorm_mPeakCenter_[oddRun, evenRun]_sbjMeanSwarm.pdf`     
        Figure showing the distribution of individual mean cross-correlation lags between decoding and HRF time courses.
    - `compHRF_[trMammal, trVehicle]_ccHistLagMean_allSbj_validCC_postTrialNorm_mPeakCenter_[oddRun, evenRun].hdf5`     
        DataFrame storing individual mean cross-correlation lags between decoding and HRF time courses.

4. Run `decode_HRF_crosscorr_splitHalf_compare.ipynb`       
    Output files:       
    - `compHRF_[trMammal, trVehicle]_odd_even_scatter_allSbj.pdf`       
        Figure comparing individual mean cross-correlation lags between odd and even runs (Supplementary Figure 7D).