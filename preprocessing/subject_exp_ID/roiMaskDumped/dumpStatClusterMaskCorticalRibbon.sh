#!/usr/bin/env bash
#
# dumpStatClusterMaskCorticalRibbon.sh
#	Define masks thresholded by statistical values of functional localizer session within coregistered cortical gray matter mask
#	Two files are created: 
#		1) Individual cortical gray matter mask resampled to fit to stat file resolution
#		2) Active cluster mask defined by statistical values of functional localizer session within the resampled individual cortical gray matter mask
#
# written by Yoichi Miyawaki (yoichi.miyawaki@uec.ac.jp)

sbjID=S7
sbjFlocID=S7
sbjAnatID=S7

statDir=../${sbjFlocID}_flocIntScr.results

statData=stats.${sbjFlocID}_flocIntScr_REML+orig

statID=14 # intact - scramble contrast
statThrsID=14
NNmode=1
clustSize=40
thrsPvalHigh=0.001
atlasMaskDir=../invWarp
atlasMask=${sbjAnatID}_ribbon_WARP_to_${sbjID}_epiBase.nii

clipThrs=0.5

roiMaskPrefix=${statData%+*}_tstat_p${thrsPvalHigh//./}_onesided_atlasMasked_indvGM

# Resampling cortical gray matter mask to fit to stat file resolution
atlasMaskResampled=${atlasMask%.*}_statResol+orig

saveDir=.

3dfractionize \
	-template ${statDir}/${statData} \
	-input ${atlasMaskDir}/${atlasMask} \
	-clip ${clipThrs} \
	-preserve \
	-prefix ${saveDir}/${atlasMaskResampled} \
	-overwrite

3dClusterize 						\
	-1Dformat 						\
	-inset ${statDir}/${statData} 				\
	-idat ${statID} 				\
	-ithr ${statThrsID} 			\
	-NN ${NNmode} 					\
	-clust_nvox ${clustSize} 		\
	-pref_map ${saveDir}/${roiMaskPrefix} 		\
	-mask ${saveDir}/${atlasMaskResampled}		\
	-1sided RIGHT_TAIL p=${thrsPvalHigh} \
	-overwrite

#end
