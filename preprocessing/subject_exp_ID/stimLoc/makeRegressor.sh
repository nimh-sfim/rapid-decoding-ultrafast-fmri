#!/usr/bin/env bash
#
# makeRegressor.sh
#   - make regressor for afni_proc.py
#       NOTE: Since the first scramble image block started from 0 s and ended at 10 s but the first 8-s fMRI volumes were discarded,
#             whole-run, 320-s regressors are made, and the points for the first 8 s are removed.
#       NOTE: You should first prepare stimulus timing files according to the 'onset:duration' format, named as 'intact_320s.1D' and 'scrambled_320s.1D'
#       NOTE: Here the functional localizer design used a 20-s block length (except the first and the last blocks). 
#             So this script uses dmUBLOCK(-20) as a basis function and the regressor's amplitude is normalized 
#             so that the max amplitude of the 20-s block is 1.
#
# written by Yoichi Miyawaki (yoichi.miyawaki@uec.ac.jp)
#

runVols=2560
TR=0.125
disVols=64

basis='dmUBLOCK(-20)'

3dDeconvolve \
    -nodata ${runVols} ${TR} \
    -polort -1 \
    -local_times \
    -num_stimts 2 \
    -stim_times_AM1 1 intact_320s.1D "$basis" \
    -stim_label 1 intact \
    -stim_times_AM1 2 scrambled_320s.1D "$basis" \
    -stim_label 2 scramble \
    -x1D X_320s_dmUBLOCKn20.1D \
    -x1D_stop


1d_tool.py \
    -infile X_320s_dmUBLOCKn20.1D \
    -select_rows "${disVols}..$" \
    -select_cols '0' \
    -write stim_intact_regressor_312s_dmUBLOCKn20.1D

1d_tool.py \
    -infile X_320s_dmUBLOCKn20.1D \
    -select_rows "${disVols}..$" \
    -select_cols '1' \
    -write stim_scramble_regressor_312s_dmUBLOCKn20.1D

# clean up the intermediate file
rm -f X_320s_dmUBLOCKn20.1D



