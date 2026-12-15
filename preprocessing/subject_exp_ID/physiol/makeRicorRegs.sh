#!/usr/bin/env bash
#
# makeRicorRegs.sh 
#   Make 1D regressors for physiological signals
#   The commands should be run for each functional run
#   The following command lines are examples from a representative subject used in the paper 


subject_exp_ID=S7

./retrots_apply.sh ./ ${subject_exp_ID}_flocIntScr001 ${subject_exp_ID}_flocIntScr001 "0 0.04 0.0825 0 0.04 0.0825 0 0.04 0.0825"

./retrots_apply.sh ./ ${subject_exp_ID}_mainInt001 ${subject_exp_ID}_mainInt001 "0 0.04 0.0825 0 0.04 0.0825 0 0.04 0.0825"

./retrots_apply.sh ./ ${subject_exp_ID}_mainInt002 ${subject_exp_ID}_mainInt002 "0 0.0425 0.085 0 0.0425 0.085 0 0.0425 0.085"

./retrots_apply.sh ./ ${subject_exp_ID}_mainInt003 ${subject_exp_ID}_mainInt003 "0 0.04 0.0825 0 0.04 0.0825 0 0.04 0.0825"

./retrots_apply.sh ./ ${subject_exp_ID}_mainInt004 ${subject_exp_ID}_mainInt004 "0 0.0425 0.085 0 0.0425 0.085 0 0.0425 0.085"

./retrots_apply.sh ./ ${subject_exp_ID}_mainInt005 ${subject_exp_ID}_mainInt005 "0 0.0425 0.085 0 0.0425 0.085 0 0.0425 0.085"

./retrots_apply.sh ./ ${subject_exp_ID}_mainInt006 ${subject_exp_ID}_mainInt006 "0 0.04 0.0825 0 0.04 0.0825 0 0.04 0.0825"

./retrots_apply.sh ./ ${subject_exp_ID}_mainInt007 ${subject_exp_ID}_mainInt007 "0 0.0425 0.0825 0 0.0425 0.0825 0 0.0425 0.0825"

./retrots_apply.sh ./ ${subject_exp_ID}_mainInt008 ${subject_exp_ID}_mainInt008 "0 0.04 0.0825 0 0.04 0.0825 0 0.04 0.0825"

./retrots_apply.sh ./ ${subject_exp_ID}_mainInt009 ${subject_exp_ID}_mainInt009 "0 0.0425 0.085 0 0.0425 0.085 0 0.0425 0.085"

./retrots_apply.sh ./ ${subject_exp_ID}_mainInt010 ${subject_exp_ID}_mainInt010 "0 0.0425 0.0825 0 0.0425 0.0825 0 0.0425 0.0825"
