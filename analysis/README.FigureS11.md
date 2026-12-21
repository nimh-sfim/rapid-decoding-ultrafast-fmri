# Make materials for Supplementary Figure 11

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
5. `${EXPDIR}/decode/decode.py` should be run with `-nw 0` for all subjects.
6. `${EXPDIR}/decode/decode.py` with `-nw 0` and label shuffling should be run for all subjects.
7. `${EXPDIR}/HRF/compHRF.py` should be run with `-nw 0` for all subjects.
8. `detectDecodingOnset.ipynb` should be run beforehand (see `README.Figure3.md`).
9. Output files are stored in the `hdf5/`, `npz/`, and `pdf/` subdirectories according to their file formats.
10. All notebooks should be run from top to bottom in Jupyter Notebook.
11. The notebook `detectDecodingOnset_unsmoothed.ipynb` uses parallel file loading with 24 workers (`nWorkers = 24`). Adjust `nWorkers` according to your computing environment.


PROCEDURE: 
1. Run `decodeUnsmoothed.ipynb`     
    Output files:       
    - `decode_sbjAll_postTrialNorm_unsmoothed.hdf5`     
        DataFrames storing individual decoding results for the unsmoothed condition.
    - `decode_sbjMean_postTrialNorm_unsmoothed.npz`     
        Summary of the decoding time course for the unsmoothed condition.
    - `decode_sbjMean_postTrialNorm_unsmoothed.pdf`     
        Figure showing the decoding result for the unsmoothed condition.

2. Run `decode_HRF_compare_unsmoothed.ipynb`        
    Output files:       
    - `compHRF_[trMammal, trVehicle]_timecourse_sbjAll_postTrialNorm_ccValid_mPeakCenter_unsmoothed.hdf5`       
        DataFrames storing individual HRF results for the unsmoothed condition.
    - `compHRF_[trMammal, trVehicle]_timecourse_sbjMean_postTrialNorm_ccValid_mPeakCenter_unsmoothed.npz`
        Summary of the time course of HRF averaged across subjects for the unsmoothed condition.
    - `compHRF_[trMammal, trVehicle]_timecourse_sbjMean_postTrialNorm_ccValid_mPeakCenter_unsmoothed.pdf`
        Figure showing the HRF averaged across subjects for the unsmoothed condition.
    - `decode_HRF_compare_postTrialNorm_ccValid_mPeakCenter_unsmoothed.pdf`
        Figure comparing the time courses of decoding accuracy and HRF averaged across participants for the unsmoothed condition (Supplementary Figure 11A).
    
3. Run `detectDecodingOnset_unsmoothed.ipynb`       
    Output files:       
    - `decodeOnset_max_cmass_postTrialNorm_unsmoothed.hdf5`     
        DataFrame storing individual decoding onset and peak results for the unsmoothed condition.
    - `decodeOnset_max_cmass_postTrialNorm_unsmoothed.pdf`      
        Figure showing decoding onset for the unsmoothed condition.
    - `decode_sbjMean_postTrialNorm_smoothed_vs_unsmoothed_compare_peakAccuracy.pdf`       
        Figure showing comparison of peak decoding accuracy between smoothed and unsmoothed conditions (Supplementary Figure 11B).
    - `decodeOnset_max_cmass_postTrialNorm_smoothed_unsmoothed.pdf`      
        Figure showing comparison of decoding onset between smoothed and unsmoothed conditions (Supplementary Figure 11C).

4. Run `decodeCalcEffSize_unsmoothed.ipynb`     
    Output file:        
    - `Cohens_d_timecourse_with_CI_unsmoothed.pdf`      
        Figure showing time course of effect size (Cohen's d) with 95% confidence intervals for the unsmoothed condition (Supplementary Figure 11D).

5. Run `decode_HRF_crosscorr_unsmoothed.ipynb`      
    Output files:       
    - `compHRF_[trMammal, trVehicle]_ccHistProb_allSbj_validCC_postTrialNorm_mPeakCenter_unsmoothed.hdf5`
        DataFrame storing individual probability distributions of cross-correlation lags between decoding and HRF time courses.
    - `compHRF_[trMammal, trVehicle]_ccHistVars_allSbj_validCC_postTrialNorm_mPeakCenter_unsmoothed.npz`
        Summary of the group-averaged probability distribution and mean cross-correlation lag.
    - `compHRF_[trMammal, trVehicle]_ccHistProb_allSbj_validCC_postTrialNorm_mPeakCenter_unsmoothed_probOverlay_allSbj.pdf`
        Figure showing probability distributions of cross-correlation lags between decoding and HRF time courses (Supplementary Figures 11E and 11F).
    - `compHRF_[trMammal, trVehicle]_ccHistLagMean_allSbj_validCC_postTrialNorm_mPeakCenter_unsmoothed_sbjMeanSwarm.pdf`
        Figure showing the distribution of individual mean cross-correlation lags between decoding and HRF time courses (Supplementary Figures 11G and 11H).
    - `compHRF_[trMammal, trVehicle]_ccHistLagMean_allSbj_validCC_postTrialNorm_mPeakCenter_unsmoothed.hdf5`
        DataFrame storing individual mean cross-correlation lags between decoding and HRF time courses.
