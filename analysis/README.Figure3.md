# Make materials for Figure 3

REQUIREMENTS:
1. All paths in this document are relative to `${EXPDIR}`.
2. Preprocessed data files (hdf5 and json format) should be stored in:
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
5. `${EXPDIR}/decode/decode.py` should be run for all subjects.
6. `${EXPDIR}/decode/decode.py` with label shuffling should be run for all subjects.
7. `${EXPDIR}/HRF/compHRF.py` should be run for all subjects.
8. `${EXPDIR}/HRF/compHRF_signFlip.py` should be run for all subjects.
9. Output files are stored in the `hdf5/`, `npz/`, and `pdf/` subdirectories according to their file formats.
10. All notebooks should be executed from top to bottom in Jupyter Notebook.
11. The notebook `detectDecodingOnset.ipynb` uses parallel file loading with 24 workers (`nWorkers = 24`). Adjust `nWorkers` according to your computing environment.


PROCEDURE: 
1. Run `decode.ipynb`   
    Output files:
    - `decode_sbjAll_postTrialNorm.hdf5`    
        DataFrames storing individual decoding results.
    - `decode_sbjMean_postTrialNorm.npz`    
        Summary of time course of the decoding results.
    - `decode_sbjMean_postTrialNorm.pdf`    
        Figure showing the decoding result.

2. Run `decode_HRF_compare.ipynb`   
    Output files:
    - `compHRF_[trMammal, trVehicle]_timecourse_sbjAll_postTrialNorm_ccValid_mPeakCenter.hdf5`      
        DataFrames storing individual HRF results.
    - `compHRF_[trMammal, trVehicle]_timecourse_sbjMean_postTrialNorm_ccValid_mPeakCenter.npz`      
        Summary of the time course of HRF averaged across subjects.
    - `compHRF_[trMammal, trVehicle]_timecourse_sbjMean_postTrialNorm_ccValid_mPeakCenter.pdf`      
        Figure showing the HRF averaged across subjects.
    - `decode_HRF_compare_postTrialNorm_ccValid_mPeakCenter.pdf`    
        Figure comparing the time courses of decoding accuracy and HRF averaged across participants (Figure 3B).
    
3. Run `detectHRFOnset.ipynb`       
    Output file:   
    - `HRFOnset_max_cmass_postTrialNorm.hdf5`   
        DataFrame storing individual HRF onset and peak results.

    NOTE: This output file is required by `detectDecodingOnset.ipynb`.

4. Run `detectDecodingOnset.ipynb`      
    Output files:
    - `decodeOnset_max_cmass_postTrialNorm.hdf5`        
        DataFrame storing individual decoding onset and peak results.
    - `decodeOnset_max_cmass_postTrialNorm.pdf`     
        Figure showing decoding onset (Figure 3C).

    NOTE: The following files are used for Supplementary Figures 4 and 6.
    - `decode_HRF_compare_onsetLatency.pdf`     
        Comparison of decoding and HRF onset times (Supplementary Figure 6A).
    - `decode_HRF_compare_peakLatency.pdf`      
        Comparison of decoding and HRF peak times (Supplementary Figure 6B).
    - `decode_HRF_compare_onsetToPeakTime.pdf`      
        Comparison of decoding and HRF onset-to-peak intervals (Supplementary Figure 6C).
    - `decodeOnset_vs_peakValue_correlation.pdf`        
        Correlation between decoding onset and peak accuracy (Supplementary Figure 4).


5. Run `decodeCalcEffSize.ipynb`        
    Output file:
    - `Cohens_d_timecourse_with_CI.pdf`     
        Time course of effect size (Cohen's d) with 95% confidence intervals (Figure 3D).

