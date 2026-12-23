# Main analysis for HRF calculation

## REQUIREMENTS:
1. All paths are relative to the `${EXPDIR}` directory.
2. Preprocessed data files (hdf5 and json format) should be stored in 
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
5. The corresponding decoding analyses described in `README.decode.md` should be completed before running these HRF analyses.

## PROCEDURE:
## Calculating HRF for each superordinate-level object category
NOTE: In the paper, we described the object categories as "animal" and "vehicle".
In the actual coding, we follow ImageNet convention and named them as "mammal vs. vehicle".
The "mammal" is a superordinate category containing "male", "female", "toy poodle", and "Siberian husky".
The "vehicle" is the other superordinate category containing "jeep", "sports car", "airliner", and "fighter".

1. Move to `${EXPDIR}/HRF` directory
2. Run the following command:
   ```
   python compHRF.py -sbjDir ${subject_exp_ID} -sbj ${subject_exp_ID}
   ```
3. HRFs will be saved under `${EXPDIR}/results/${subject_exp_ID}/result.thrsXp` directory. X can be changed according to the threshold for outlier removal. Under this directory, you will find the hierarchical directory structure depending on your setting of the parameter. If it is default setup, it will be 
   ```
   ${EXPDIR}/results/${subject_exp_ID}/result.thrs1p/mask_intact_vs_scramble_tstat_onesided_p0001_clusterNN1vx40_GlasserMasked/compHRF_indvGM/HVC/voxel.top400/super.postTrialNorm.ccInvalidReject.mPeak/ 
   ```
   Under this directory, there should be the following files and a directory:

   a. Results-storing npz files
      ```
      ${subject_exp_ID}_trMammal_vs_trVehicle_nVolWin3both_winAvrtAvr_compHRF_trMammal.npz
      ${subject_exp_ID}_trMammal_vs_trVehicle_nVolWin3both_winAvrtAvr_compHRF_trVehicle.npz
      ```
   b. Decoding and HRF comparison
      ```
      ${subject_exp_ID}_trMammal_vs_trVehicle_nVolWin3both_winAvrtAvr_compHRF_trMammal.pdf
      ${subject_exp_ID}_trMammal_vs_trVehicle_nVolWin3both_winAvrtAvr_compHRF_trVehicle.pdf
      ```
   c. Latency-sorted voxel-wise HRFs
      ```
      ${subject_exp_ID}_trMammal_vs_trVehicle_nVolWin3both_winAvrtAvr_sortedHRF_L2norm_trMammal.pdf
      ${subject_exp_ID}_trMammal_vs_trVehicle_nVolWin3both_winAvrtAvr_sortedHRF_L2norm_trVehicle.pdf
      ```
   d. Lag histograms of cross-correlation between decoding and voxel-wise HRF time course
      ```
      ${subject_exp_ID}_trMammal_vs_trVehicle_nVolWin3both_winAvrtAvr_compHRF_trMammal_ccLagHist_valid_decCenterPeak.pdf
      ${subject_exp_ID}_trMammal_vs_trVehicle_nVolWin3both_winAvrtAvr_compHRF_trVehicle_ccLagHist_valid_decCenterPeak.pdf
      ```
   e. Figures for checking cross-correlation validity
   Under `voxelCorrCheck` directory:

   e-1. Cross-correlation waveforms for each voxel. If the cross-correlation peak (vertical red line) is not within vertical green lines, the voxel's cross-correlation is invalid and removed from the calculation of cross-correlation histogram. If multiple maxima of the cross-correlation function are detected, their center is used as the lag when they are consecutive. Otherwise, the lag is treated as invalid. The file names are like:
      ```
      ${subject_exp_ID}_trMammal_vs_trVehicle_nVolWin3both_winAvrtAvr_compHRF_trMammal_allVoxelWave_cc_page001.pdf
      ...
      ```
   The number '001' varies until all voxels are displayed in the files like '001', '002', ... (5 x 6 panels are displayed in one file, each panel corresponds to each voxel).

   e-2. Waveform comparisons between the time course of decoding and HRF. The file names are like:
      ```
      ${subject_exp_ID}_trMammal_vs_trVehicle_nVolWin3both_winAvrtAvr_compHRF_trMammal_allVoxelWave_page001.pdf
      ...
      ```
   The number '001' varies until all voxels are displayed in the files like '001', '002', ... (5 x 6 panels are displayed in one file, each panel corresponds to each voxel). In each panel, the red line represents decoding accuracy and the blue line represents HRF. The decoding time course is shifted in time to compensate cross-correlation temporal lags. So the waveform overlap represents how each waveform matches each other after shifting the lag. If the center of the decoding peaks after temporal shifting falls outside the time range of the HRF, the cross-correlation match is considered 'invalid' and marked with different colors (decoding with orange and HRF with purple), and the panel is framed with the red thick line. These 'invalid match' voxels are removed from computations of the lag histogram.


## Calculating HRF for each subordinate-level object category
HRF for all eight object categories at the subordinate level ('Male','Female','SiberianHusky','ToyPoodle','AirLiner','Fighter','Jeep',and 'SportsCar') can be calculated as follows. The HRF for each subordinate category is compared with the time course of overall eight-way decoding accuracy.

1. Move to `${EXPDIR}/HRF` directory
2. Run the following command:
   ```
   python compHRFSub8way.py -sbjDir ${subject_exp_ID} -sbj ${subject_exp_ID}
   ```
3. HRFs will be saved under `${EXPDIR}/results/${subject_exp_ID}/result.thrsXp` directory. X can be changed according to the threshold for outlier removal. Under this directory, you will find the hierarchical directory structure depending on your setting of the parameter. If it is default setup, it will be 
   ```
   ${EXPDIR}/results/${subject_exp_ID}/result.thrs1p/mask_intact_vs_scramble_tstat_onesided_p0001_clusterNN1vx40_GlasserMasked/compHRF_indvGM/HVC/voxel.top400/sub8way.postTrialNorm.ccInvalidReject.mPeak/
   ```
   Under this directory, there should be the following files and a directory:

   a. Results-storing npz files
      ```
      ${subject_exp_ID}_sub8way_nVolWin3both_winAvrtAvr_compHRF_tr[either of 8 subordinate category names].npz
      ...
      ```
   b. Decoding and HRF comparison
      ```
      ${subject_exp_ID}_sub8way_nVolWin3both_winAvrtAvr_compHRF_tr[either of 8 subordinate category names].pdf
      ...
      ```
   c. Latency-sorted voxel-wise HRFs
      ```
      ${subject_exp_ID}_sub8way_nVolWin3both_winAvrtAvr_sortedHRF_L2norm_tr[either of 8 subordinate category names].pdf
      ...
      ```
   d. Lag histograms of cross-correlation between decoding and voxel-wise HRF time course
      ```
      ${subject_exp_ID}_sub8way_nVolWin3both_winAvrtAvr_compHRF_tr[either of 8 subordinate category names]_ccLagHist_valid_decCenterPeak.pdf
      ...
      ```
   e. Figures for checking cross-correlation validity
   Under `voxelCorrCheck` directory:

   e-1. Cross-correlation waveforms for each voxel. If the cross-correlation peak (vertical red line) is not within vertical green lines, the voxel's cross-correlation is invalid and removed from the calculation of cross-correlation histogram. If multiple maxima of the cross-correlation function are detected, their center is used as the lag when they are consecutive. Otherwise, the lag is treated as invalid. The file names are like:
      ```
      ${subject_exp_ID}_sub8way_nVolWin3both_winAvrtAvr_compHRF_tr[either of 8 subordinate category names]_allVoxelWave_cc_page001.pdf
      ...
      ```
   The number '001' varies until all voxels are displayed in the files like '001', '002', ... (5 x 6 panels are displayed in one file, each panel corresponds to each voxel).

   e-2. Waveform comparisons between the time course of decoding and HRF. The file names are like:
      ```
      ${subject_exp_ID}_sub8way_nVolWin3both_winAvrtAvr_compHRF_tr[either of 8 subordinate category names]_allVoxelWave_page001.pdf
      ...
      ```
   The number '001' varies until all voxels are displayed in the files like '001', '002', ... (5 x 6 panels are displayed in one file, each panel corresponds to each voxel). In each panel, the red line represents decoding accuracy and the blue line represents HRF of that object category. The decoding time course is shifted in time to compensate cross-correlation temporal lags. So the waveform overlap represents how each waveform matches each other after shifting the lag. If the center of the decoding peaks after temporal shifting falls outside the time range of the HRF, the cross-correlation match is considered 'invalid' and marked with different colors (decoding with orange and HRF with purple), and the panel is framed with the red thick line. These 'invalid match' voxels are removed from computations of the lag histogram.


## Calculating HRF for superordinate-level object categories using a half of the data (split half analysis)

This performs the same analysis as for the computation of HRF for the superordinate-level object categories but using half of the data (even/odd runs).

1. Move to `${EXPDIR}/HRF` directory
2. Run the following command:
   ```
   python compHRFSplitHalf.py -sbjDir ${subject_exp_ID} -sbj ${subject_exp_ID} -rp odd
   ```
   (for odd run dataset)
   or
   ```
   python compHRFSplitHalf.py -sbjDir ${subject_exp_ID} -sbj ${subject_exp_ID} -rp even
   ```
   (for even run dataset)
3. HRF for each dataset will be saved under `${EXPDIR}/results/${subject_exp_ID}/result.thrsXp` directory. X can be changed according to the threshold for outlier removal. Under this directory, you will find the hierarchical directory structure depending on your setting of the parameter. If it is default setup, it will be 
   ```
   ${EXPDIR}/results/${subject_exp_ID}/result.thrs1p/mask_intact_vs_scramble_tstat_onesided_p0001_clusterNN1vx40_GlasserMasked/compHRF_indvGM/HVC/voxel.top400/super.postTrialNorm.ccInvalidReject.mPeak.oddRun/
   ```
   or
   ```
   ${EXPDIR}/results/${subject_exp_ID}/result.thrs1p/mask_intact_vs_scramble_tstat_onesided_p0001_clusterNN1vx40_GlasserMasked/compHRF_indvGM/HVC/voxel.top400/super.postTrialNorm.ccInvalidReject.mPeak.evenRun/
   ```
   Under this directory, there should be the following files and a directory:

   a. Results-storing npz files
      ```
      ${subject_exp_ID}_trMammal_vs_trVehicle_nVolWin3both_winAvrtAvr_compHRF_tr[Mammal or Vehicle]_[odd or even]Run.npz
      ```
   b. Decoding and HRF comparison
      ```
      ${subject_exp_ID}_trMammal_vs_trVehicle_nVolWin3both_winAvrtAvr_compHRF_tr[Mammal or Vehicle]_[odd or even]Run.pdf
      ```
   c. Latency-sorted voxel-wise HRFs
      ```
      ${subject_exp_ID}_trMammal_vs_trVehicle_nVolWin3both_winAvrtAvr_sortedHRF_L2norm_tr[Mammal or Vehicle]_[odd or even]Run.pdf
      ```
   d. Lag histograms of cross-correlation between decoding and voxel-wise HRF time course
      ```
      ${subject_exp_ID}_trMammal_vs_trVehicle_nVolWin3both_winAvrtAvr_compHRF_tr[Mammal or Vehicle]_ccLagHist_valid_decCenterPeak_[odd or even]Run.pdf
      ```
   e. Figures for checking cross-correlation validity
   Under `voxelCorrCheck` directory:

   e-1. Cross-correlation waveforms for each voxel. If the cross-correlation peak (vertical red line) is not within vertical green lines, the voxel's cross-correlation is invalid and removed from the calculation of cross-correlation histogram. If multiple maxima of the cross-correlation function are detected, their center is used as the lag when they are consecutive. Otherwise, the lag is treated as invalid. The file names are like:
      ```
      ${subject_exp_ID}_trMammal_vs_trVehicle_nVolWin3both_winAvrtAvr_compHRF_tr[Mammal or Vehicle]_[odd or even]Run_allVoxelWave_cc_page001.pdf
      ```
   The number '001' varies until all voxels are displayed in the files like '001', '002', ... (5 x 6 panels are displayed in one file, each panel corresponds to each voxel).

   e-2. Waveform comparisons between the time course of decoding and HRF. The file names are like:
      ```
      ${subject_exp_ID}_trMammal_vs_trVehicle_nVolWin3both_winAvrtAvr_compHRF_tr[Mammal or Vehicle]_[odd or even]Run_allVoxelWave_page001.pdf
      ```
   The number '001' varies until all voxels are displayed in the files like '001', '002', ... (5 x 6 panels are displayed in one file, each panel corresponds to each voxel). In each panel, the red line represents decoding accuracy and the blue line represents HRF of that object category. The decoding time course is shifted in time to compensate cross-correlation temporal lags. So the waveform overlap represents how each waveform matches each other after shifting the lag. If the center of the decoding peaks after temporal shifting falls outside the time range of the HRF, the cross-correlation match is considered 'invalid' and marked with different colors (decoding with orange and HRF with purple), and the panel is framed with the red thick line. These 'invalid match' voxels are removed from computations of the lag histogram.


## Calculating HRF for each superordinate-level object category without temporal smoothing
1. Move to `${EXPDIR}/HRF` directory
2. Run the same python code but with an `-nw 0` option as:
   ```
   python compHRF.py -sbjDir ${subject_exp_ID} -sbj ${subject_exp_ID} -nw 0
   ```
   This sets the temporal smoothing window to a single time point, equivalent to applying no temporal smoothing.
   You will find the results in the same location as described above for the HRF calculation after smoothing (identical to `-nw 3`) and accordingly the file names are changed from `nVolWin3both` to `nVolWin0both`.


## Latency-stratified HRF calculation
1. Move to `${EXPDIR}/HRF` directory
2. Run the following command:
   ```
   python compHRFLatencyGroup.py -sbjDir ${subject_exp_ID} -sbj ${subject_exp_ID}
   ```
3. HRF for each latency group will be saved under `${EXPDIR}/results/${subject_exp_ID}/result.thrsXp` directory. X can be changed according to the threshold for outlier removal. Under this directory, you will find the hierarchical directory structure depending on your setting of the parameters. If it is default setup, it will be 
   ```
   ${EXPDIR}/results/${subject_exp_ID}/result.thrs1p/mask_intact_vs_scramble_tstat_onesided_p0001_clusterNN1vx40_GlasserMasked/compHRF_indvGM/HVC/voxel.top400.latencyEvenSplit/super.postTrialNorm.categoryAvr.ccInvalidReject.mPeak/ 
   ```
   Under this directory, there should be the following files and a directory:

   a. Results-storing npz files
      ```
      ${subject_exp_ID}_trMammal_vs_trVehicle_nVolWin3both_winAvrtAvr_compHRF_categoryAvr_latOrderVox[Group 1 start voxel order]to[Group 1 end voxel order].npz
      ...
      ${subject_exp_ID}_trMammal_vs_trVehicle_nVolWin3both_winAvrtAvr_compHRF_categoryAvr_latOrderVox[Group N start voxel order]to[Group N end voxel order].npz
      ```
   b. Decoding and HRF comparison
      ```
      ${subject_exp_ID}_trMammal_vs_trVehicle_nVolWin3both_winAvrtAvr_compHRF_categoryAvr_latOrderVox[Group 1 start voxel order]to[Group 1 end voxel order].pdf
      ...
      ${subject_exp_ID}_trMammal_vs_trVehicle_nVolWin3both_winAvrtAvr_compHRF_categoryAvr_latOrderVox[Group N start voxel order]to[Group N end voxel order].pdf
      ```
   c. Latency-sorted voxel-wise HRFs
      ```
      ${subject_exp_ID}_trMammal_vs_trVehicle_nVolWin3both_winAvrtAvr_sortedHRF_L2norm_categoryAvr_latOrderVox[Group 1 start voxel order]to[Group 1 end voxel order].pdf
      ...
      ${subject_exp_ID}_trMammal_vs_trVehicle_nVolWin3both_winAvrtAvr_sortedHRF_L2norm_categoryAvr_latOrderVox[Group N start voxel order]to[Group N end voxel order].pdf
      ```
      and
      ```
      ${subject_exp_ID}_trMammal_vs_trVehicle_nVolWin3both_winAvrtAvr_sortedHRF_L2norm_categoryAvr_allVox[all voxel number].pdf
      ```
   The last file contains results without latency splitting for reference. For latency-stratified analysis, "animal" and "vehicle" categories are averaged and a single HRF will be generated for each latency group. See details in the paper.

   d. Lag histograms of cross-correlation between decoding and voxel-wise HRF time course
      ```
      ${subject_exp_ID}_trMammal_vs_trVehicle_nVolWin3both_winAvrtAvr_compHRF_categoryAvr_ccLagHist_latOrderVox[Group 1 start voxel order]to[Group 1 end voxel order]_valid_decCenterPeak.pdf
      ...
      ${subject_exp_ID}_trMammal_vs_trVehicle_nVolWin3both_winAvrtAvr_compHRF_categoryAvr_ccLagHist_latOrderVox[Group N start voxel order]to[Group N end voxel order]_valid_decCenterPeak.pdf
      ```
   e. Figures for checking cross-correlation validity
   Under `voxelCorrCheck` directory:

   e-1. Cross-correlation waveforms for each voxel. If the cross-correlation peak (vertical red line) is not within vertical green lines, the voxel's cross-correlation is invalid and removed from the calculation of cross-correlation histogram. If multiple maxima of the cross-correlation function are detected, their center is used as the lag when they are consecutive. Otherwise, the lag is treated as invalid. The file names are like:
      ```
      ${subject_exp_ID}_trMammal_vs_trVehicle_nVolWin3both_winAvrtAvr_compHRF_categoryAvr_latOrderVox[Group 1 start voxel order]to[Group 1 end voxel order]_allVoxelWave_cc_page001.pdf
      ...
      ${subject_exp_ID}_trMammal_vs_trVehicle_nVolWin3both_winAvrtAvr_compHRF_categoryAvr_latOrderVox[Group N start voxel order]to[Group N end voxel order]_allVoxelWave_cc_page001.pdf
      ```
   The number '001' varies until all voxels are displayed in the files like '001', '002', ... (5 x 6 panels are displayed in one file, each panel corresponds to each voxel).

   e-2. Waveform comparisons between the time course of decoding and HRF. The file names are like:
      ```
      ${subject_exp_ID}_trMammal_vs_trVehicle_nVolWin3both_winAvrtAvr_compHRF_categoryAvr_latOrderVox[Group 1 start voxel order]to[Group 1 end voxel order]_allVoxelWave_page001.pdf
      ...
      ${subject_exp_ID}_trMammal_vs_trVehicle_nVolWin3both_winAvrtAvr_compHRF_categoryAvr_latOrderVox[Group N start voxel order]to[Group N end voxel order]_allVoxelWave_page001.pdf
      ...
      ```
   The number '001' varies until all voxels are displayed in the files like '001', '002', ... (5 x 6 panels are displayed in one file, each panel corresponds to each voxel). In each panel, the red line represents decoding accuracy and the blue line represents HRF. The decoding time course is shifted in time to compensate cross-correlation temporal lags. So the waveform overlap represents how each waveform matches each other after shifting the lag. If the center of the decoding peaks after temporal shifting falls outside the time range of the HRF, the cross-correlation match is considered 'invalid' and marked with different colors (decoding with orange and HRF with purple), and the panel is framed with the red thick line. These 'invalid match' voxels are removed from computations of the lag histogram.

   The base file names of all these files can change according to the parameter you choose. N can be changed (default: 4). The start voxel index is inclusive and the end voxel index is exclusive.


## Sign-flip permutation analysis
### For each superordinate-level object category
You can generate a null distribution of HRF waveforms using a sign-flip permutation procedure, in which each trial's ROI-averaged HRF is randomly multiplied by either +1 or −1 before averaging across trials. The randomly-weighted (+1/-1) ROI-averaged HRFs can be prepared by the following procedure.

1. Move to `${EXPDIR}/HRF` directory
2. Run the following command, for example:
   ```
   python compHRF_signFlip.py -sbjDir ${subject_exp_ID} -sbj ${subject_exp_ID} -shfl_s 0 -shfl_e 500
   ```
   In this case, 500 sign-flip permutations are performed to generate a null distribution of the HRF. You can change shuffle seed numbers if necessary. The start seed is inclusive and the end seed is exclusive. The end seed must be greater than the start seed.
3. Results will be saved under `${EXPDIR}/results/${subject_exp_ID}/result.thrsXp` directory. X can be changed according to the threshold for outlier removal. Under this directory, you will find the hierarchical directory structure depending on your setting of the parameter. If it is default setup, it will be 
   ```
   ${EXPDIR}/results/${subject_exp_ID}/result.thrs1p/mask_intact_vs_scramble_tstat_onesided_p0001_clusterNN1vx40_GlasserMasked/compHRF_indvGM/HVC/voxel.top400/super.postTrialNorm.stdTrial.shuffle/ 
   ```
   Under this directory, there should be the following files:

   a. Results-storing npz files
      ```
      ${subject_exp_ID}_trMammal_vs_trVehicle_nVolWin3both_winAvrtAvr_compHRF_trMammal_signFlip.npz
      ${subject_exp_ID}_trMammal_vs_trVehicle_nVolWin3both_winAvrtAvr_compHRF_trVehicle_signFlip.npz
      ```
   b. Comparison between the original HRF and randomly-weighted HRFs for a null distribution
      ```
      ${subject_exp_ID}_trMammal_vs_trVehicle_nVolWin3both_winAvrtAvr_compHRF_trMammal_signFlip.pdf
      ${subject_exp_ID}_trMammal_vs_trVehicle_nVolWin3both_winAvrtAvr_compHRF_trVehicle_signFlip.pdf
      ```
   c. Time course of the original HRF and randomly-weighted HRFs for a null distribution converted into t-values
      ```
      ${subject_exp_ID}_trMammal_vs_trVehicle_nVolWin3both_winAvrtAvr_tval_trMammal_signFlip.pdf
      ${subject_exp_ID}_trMammal_vs_trVehicle_nVolWin3both_winAvrtAvr_tval_trVehicle_signFlip.pdf
   ```
### For latency-stratified analysis
You can similarly generate null distributions of HRF waveforms ('animal' and 'vehicle' categories are averaged for this analysis. See details in the paper) by the following procedure.

1. Move to `${EXPDIR}/HRF` directory
2. Run the following command, for example:
   ```
   python compHRFLatencyGroup_signFlip.py -sbjDir ${subject_exp_ID} -sbj ${subject_exp_ID} -shfl_s 0 -shfl_e 500
   ```
   In this case, 500 sign-flip permutations are performed to generate a null distribution of the HRF. You can change shuffle seed numbers if necessary. The start seed is inclusive and the end seed is exclusive. The end seed must be greater than the start seed.
3. Results will be saved under `${EXPDIR}/results/${subject_exp_ID}/result.thrsXp` directory. X can be changed according to the threshold for outlier removal. Under this directory, you will find the hierarchical directory structure depending on your setting of the parameter. If it is default setup, it will be 
   ```
   ${EXPDIR}/results/${subject_exp_ID}/result.thrs1p/mask_intact_vs_scramble_tstat_onesided_p0001_clusterNN1vx40_GlasserMasked/compHRF_indvGM/HVC/voxel.top400.latencyEvenSplit/super.postTrialNorm.categoryAvr.stdTrial.shuffle/
   ```
   Under this directory, there should be the following files:

   a. Results-storing npz files
      ```
      ${subject_exp_ID}_trMammal_vs_trVehicle_nVolWin3both_winAvrtAvr_compHRF_categoryAvr_latOrderVox[Group N start voxel order]to[Group N end voxel order]_signFlip.npz
      ...
      ```
   b. Comparison between the original HRF and randomly-weighted HRFs for a null distribution
      ```
      ${subject_exp_ID}_trMammal_vs_trVehicle_nVolWin3both_winAvrtAvr_compHRF_categoryAvr_latOrderVox[Group N start voxel order]to[Group N end voxel order]_signFlip.pdf
      ...
      ```
   c. Time course of the original HRF and randomly-weighted HRFs for a null distribution converted into t-values
      ```
      ${subject_exp_ID}_trMammal_vs_trVehicle_nVolWin3both_winAvrtAvr_tval_categoryAvr_latOrderVox[Group N start voxel order]to[Group N end voxel order]_signFlip.pdf
      ...
      ```

