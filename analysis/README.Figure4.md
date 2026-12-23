# Make materials for Figure 4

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
5. `${EXPDIR}/decode/decode.py` should be run for all subjects.
6. `${EXPDIR}/decode/decode.py` with label shuffling should be run for all subjects.
7. `${EXPDIR}/decode/decode.py` should be run for all subjects with the univariate mode.
8. `${EXPDIR}/decode/decode.py` with label shuffling should be run for all subjects with the univariate mode.
9. `decode.ipynb` and `detectDecodingOnset.ipynb` described in README.Figure3.md should be run before running the notebooks below.
10. Output files are stored in the `hdf5/`, `npz/`, and `pdf/` subdirectories according to their file formats.
11. All notebooks should be executed from top to bottom in Jupyter Notebook.
12. The notebook `detectDecodingOnset_univar.ipynb` uses parallel file loading with 24 workers (`nWorkers = 24`). Adjust `nWorkers` according to your computing environment.

## PROCEDURE: 
1. Run `decodeUniVar.ipynb`     
    Output files:
    - `decodeUniVar_sbjAll_postTrialNorm.hdf5`      
        DataFrames storing individual univariate decoding results.
    - `decodeUniVar_sbjMean_postTrialNorm.npz`      
        Summary of the time course of univariate decoding results.
    - `decodeUniVar_sbjMean_postTrialNorm.pdf`      
        Figure showing univariate decoding results.
    - `decode_comp_MultiVar_UniVar_postTrialNorm.pdf`       
        Figure comparing multivariate and univariate decoding results (Figure 4A).
    - `decode_comp_MultiVar_UniVar_postTrialNorm_paired_t_test.pdf`     
        Time course of t-values and p-values obtained for the paired comparison.
    - `decode_comp_MultiVar_UniVar_postTrialNorm_sigCheckBySignFlipClusterMass.pdf`     
        Figure showing significant time intervals identified by the cluster-based sign-flip permutation test (Figure 4A).

2. Run `detectDecodingOnset_univar.ipynb`       
    Output files:
    - `decodeUniVarOnset_max_cmass_postTrialNorm.hdf5`      
        DataFrame storing individual univariate decoding onset and peak results.
    - `decodeUniVarOnset_max_cmass_postTrialNorm.pdf`       
        Figure showing univariate decoding onset.
    - `decodeUnivarOnset_swarm_mv_uv_allSbj.pdf`        
        Comparison of multivariate and univariate decoding onset (Figure 4B).
    - `decodeUnivarPeakValue_swarm_mv_uv_allSbj.pdf`        
        Comparison of multivariate and univariate peak decoding accuracy (Figure 4D).

3. Run `decodeCalcEffSize_univar.ipynb`     
    Output file:
    - `Cohens_d_timecourse_with_CI_univar.pdf`      
        Time course of effect size (Cohen's d) with 95% confidence intervals for univariate decoding (Figure 4C).

