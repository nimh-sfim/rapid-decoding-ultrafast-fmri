# Make materials for Figure 8 and Supplementary Figure 10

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
4. In the codes, `${subject_exp_ID}` is supposed to follow the 'S'+subject ID convention as S1, S2, S3, ..., S14. If you download the test data from OpenNeuro, the subject name is represented as sub-001, sub-002,... These might be better to be renamed as S1, S2, ...
5. Sparse decoding analyses can be performed for S2, S3, S6, S7, S8, S10, S12, and S14, for whom SWI data were acquired (see `${EXPDIR}/sparse/README.sparse.md`).
6. The following CSV files should be available in `${EXPDIR}/sparse/swiSummary/`:
    - `scoreMatAll.csv`
    - `venousRatioMatAll.csv`
7. Output files are stored in the `pdf/` subdirectory.
8. The notebook should be run from top to bottom in Jupyter Notebook.

PROCEDURE:
1. Run `sparseAnalysis.ipynb` with `nSmoothingWin = 1` for Figure 8 and `nSmoothingWin = 3` for Supplementary Figure 10.

    Output files (`S` corresponds to `nSmoothingWin`):      
    - `decodeSparse_sbjMean_runmeanNorm_nSmoothWinS.pdf`        
        Figure showing the time course of sparse decoding accuracy averaged across subjects (Figures 8B and S10A).
    - `zVenousSelectionRate_sbjMean_runmeanNorm_nSmoothWinS.pdf`        
        Figure showing the time course of z-scored venous-voxel selection rates averaged across subjects.
    - `signFlipTestedSigCluster_runmeanNorm_nSmoothWinS.pdf`
        Figure showing significant temporal clusters of reduced venous voxel selection rates identified using a cluster-based sign-flip permutation test.
    - `zVenousSelectionRate_sbjMean_runmeanNorm_nSmoothWinS_withSigCluster.pdf`
        Figure showing the time course of z-scored venous-voxel selection rates with cluster significance bands (Figures 8C and S10B).