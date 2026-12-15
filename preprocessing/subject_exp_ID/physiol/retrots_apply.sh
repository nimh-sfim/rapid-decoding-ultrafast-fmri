#!/usr/bin/env bash
#
# Applying RetroTS.py to physiological signals measured by BIOPAC
#
# 20190226: the script was written by Yoichi Miyawaki (yoichi.miyawaki@uec.ac.jp)
#

samplingRate=1000	# in Hz
nSlices=9
TR=0.125			# in second
physiolDir=$1
loadPrefix=$2
savePrefix=$3
sliceTime=$4

loadDir=${physiolDir}/dat
saveDir=${physiolDir}/1D

if [ ! -e ${saveDir} ]; then
	mkdir ${saveDir}
fi

RetroTS.py \
-r ${loadDir}/${loadPrefix}_respiratory.dat		\
-c ${loadDir}/${loadPrefix}_pulseoxy.dat 		\
-p ${samplingRate} 								\
-n ${nSlices}									\
-v ${TR} 										\
-prefix ${saveDir}/${savePrefix}				\
-slice_order Custom 							\
-slice_offset "${sliceTime}"					
#-show_graphs 0

# end
