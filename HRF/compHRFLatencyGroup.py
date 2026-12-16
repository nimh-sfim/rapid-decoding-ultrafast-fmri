# compHRFLatencyGroup.py --- compute a hemodynamic response function from a series of fMRI signals (only for superordinate categories)
#                            but voxels are split into four (default values) groups and HRFs are computed for each of them.
#
# This script is originally written by Yoichi Miyawaki (yoichi.miyawaki@{nih.gov, uec.ac.jp})
#

import pandas as pd
import numpy as np
import scipy as sp
import scipy.signal as ssignal
import json as js
import sys, os, argparse

import matplotlib as mpl
import matplotlib.pyplot as plt

# lib directory should be located in ../libRapidDecode
sys.path.append(os.path.join(os.path.dirname(__file__), '../'))
from libRapidDecode import bichance

def _is_peak_center_valid_after_shift(decScore, lag_time, t_sec):
    """
    Validity check of a candidate lag for cc = correlate(decScore, hrf, 'full').

    With this convention (dec is 1st arg, hrf is 2nd):
      A peak at lag_time implies dec(t + lag_time) best matches hrf(t).
    To align dec to HRF's time frame, shift dec by lag_time:
      dec_aligned(t) = dec(t + lag_time)
    Therefore the dec peak time in HRF's frame is:
      dec_peak_t_aligned = dec_peak_t - lag_time
    However, dec_peak is sometimes multiple, so it cannot be identified uniquely.
    In this case, dec_peak is defined as the mean location between the first and the last peaks, 
    and the validity is checked based on this "center" of dec peaks.

    Then the validity criterion is: 
      dec_peak_t_aligned should be within HRF's time frame, otherwise peak-to-peak match is unlikely within the valid time frame.
    """
    dec_peak_idx_list = np.flatnonzero(decScore == np.max(decScore))
    dec_peak_t = (t_sec[dec_peak_idx_list[0]] + t_sec[dec_peak_idx_list[-1]])/2 # take the average for time, not the index.
    
    dec_peak_t_aligned = dec_peak_t - lag_time

    lo, hi = np.min(t_sec), np.max(t_sec)

    is_valid = lo <= dec_peak_t_aligned <= hi
    
    return is_valid, dec_peak_t, dec_peak_idx_list

p = argparse.ArgumentParser()
p.add_argument('-sbjDir', '--sbjDirID', type=str, required=True)
p.add_argument('-sbj', '--sbjID', type=str, required=True)
p.add_argument('-nw', '--nVolWindow', type=int, required=False, default=3)
p.add_argument('-ot', '--outlierThrs', type=int, required=False, default=1)
p.add_argument('-sts', '--statThrsPstr', type=str, required=False, default=0.001)
p.add_argument('-npv', '--nPreselectVoxel', type=str, required=False, default=400) # positive number: top # voxel, negative number: bottom # voxel, all: no selection
p.add_argument('-nlg', '--nLatencyGroup', type=int, required=False,default=4) # new option to add (2025/03/28 YM)
p.add_argument('-roi', '--roiStr', type=str, required=False, default='HVC')

args = p.parse_args()

if __name__ == '__main__':
    # get parameters from argument
    sbjDirID = args.sbjDirID
    sbjID = args.sbjID
    nVolWindow = args.nVolWindow
    outlierThrs = args.outlierThrs
    statThrsPstr = str(args.statThrsPstr).replace('.','')
    nPreselectVoxel = args.nPreselectVoxel
    nLatencyGroup = int(args.nLatencyGroup)
    roiStr = args.roiStr

    # roi list definition
    if roiStr == 'HVC':
        roiList = ['Obj_LH', 'Obj_RH']
    else:
        sys.exit('undefined ROI name')
    
    # loading dataset and parameters
    expPath = '../'
    maskSubDir = 'mask_intact_vs_scramble_tstat_onesided_p%s_clusterNN1vx40_GlasserMasked/' % statThrsPstr
    resultDir = 'results/%s/result.thrs%dp/' % (sbjDirID, outlierThrs)
    dataPath = os.path.join(expPath, 'preprocessed', sbjDirID, 'dataset', maskSubDir)

    anatMaskOption = '_indvGM'

    savePath = os.path.join(expPath, resultDir, maskSubDir, 
                            'compHRF%s/%s/voxel.top%s.latencyEvenSplit/super.postTrialNorm.categoryAvr.ccInvalidReject.mPeak/'
                            % (anatMaskOption, roiStr, nPreselectVoxel))

    datasetFileName = os.path.join(dataPath, '%s_func_anat%s_dataset.hdf5' % (sbjID, anatMaskOption))
    paramFileName = os.path.join(dataPath, '%s_func_anat%s_dataset.json' % (sbjID, anatMaskOption))

    if not os.path.exists(savePath):
        os.makedirs(savePath)

    # set target label
    targetLabelList = ['trMammal','trVehicle'] # this label filled up stim + isi period
    targetLabelEncoding = [1, 2]

    # set voxel level
    voxLevel = 1

    # select voxels with independent statistics
    statType = 'intact_vs_scramble_tval'
    if nPreselectVoxel == 'all':
        selectVoxNumStat = np.Inf
    else:
        selectVoxNumStat = int(nPreselectVoxel)

    # amount of shift TR (this could be not necessary for time-resolved decoding)
    shiftTR = 0

    # set run, volume, trial, trialVol levels
    runLevel = 0
    volLevel = 1
    trialLevel = 2
    trialVolLevel = 3

    # set method and threshold for outlier removal
    outlierMetric = 'percentSignal'

    # detrend method
    detrendWithDemean = False

    # average volume num
    timeWindowMode = 'tAvr' # average fMRI signals in the specified time windows
    #timeWindowMode = 'tOrg' # use fMRI signals in the specified time windows as is (just inflating sample size)
    #timeWindowMode = 'stFeat' # use fMRI signals in the specified time windows as spatio-temporal features (feature dimension is expanded)

    #timeWindowDirection = 'forward' # to the future
    #timeWindowDirection = 'backward' # to the past
    timeWindowDirection = 'both' # to the future and the past with given amount (doubled+1 compared to forward and backward). this can be 0 (0 means only using that single point)

    # time scanning parameters
    volStep = 1

    # statistical test parameters (binomial test)
    statClassProb = 0.5
    statAlpha = 0.05
    statSide = 'one-sided'

    decResPath = os.path.join(expPath, resultDir, maskSubDir, 
                            'decode%s/%s/voxel.top%s.latencyEvenSplit/super.postTrialNorm/'
                            % (anatMaskOption, roiStr, nPreselectVoxel))

    # 1. loading dataset
    with pd.HDFStore(datasetFileName, 'r') as df:
        fmriOrg = df['fmri']
        statOrg = df['stat']
        labelOrg = df['stim']
        respOrg = df['resp']

    # loading parameters
    with open(paramFileName, 'r') as f:
        param = js.load(f)

    # extract parameters
    TR = param['TR']

    # prerest vol length
    prerestVolLength = int(4/TR)
    if prerestVolLength != 32:
        sys.exit('prerest volume length is not presupposed 4 s')

    # 2. preprocessing (across all trials/runs)

    # select ROI/ROIs combination
    print('===== Append ROI =====')
    fmri = pd.DataFrame(data=None, index=None, columns=None, dtype=None, copy=False)
    stat = pd.DataFrame(data=None, index=None, columns=None, dtype=None, copy=False)
    for roiName in roiList:
        print('Append ROI: %s' % roiName)
        fmri = pd.concat([fmri, fmriOrg.loc[:,pd.IndexSlice[roiName,:]]], axis=1)
        stat = pd.concat([stat, statOrg.loc[:,pd.IndexSlice[roiName,:]]], axis=1)


    # select voxels (pre-selection based on localizer activation)
    print('===== Select statistically significant voxel =====')
    stat = stat.loc[statType,:]
    maxVoxelNum = len(stat)
    if maxVoxelNum >= abs(selectVoxNumStat):
        if selectVoxNumStat > 0:
            voxelMaskIdx = stat.rank(ascending=False) <= selectVoxNumStat
        else:
            voxelMaskIdx = stat.rank(ascending=True) <= abs(selectVoxNumStat)
    elif np.isinf(selectVoxNumStat):
        voxelMaskIdx = stat.rank(ascending=False) <= selectVoxNumStat
    else:
        sys.exit('===== Exit from this parameter set: too many voxels specified (but not "all") =====\n\n')

    print('%d voxels were selected' % sum(voxelMaskIdx))
    
    stat = stat.loc[voxelMaskIdx]
    fmri = fmri.loc[:,voxelMaskIdx]

    # shift TR to compensate HRF delay between stimulus label and fMRI signals
    print('===== Shift fMRI volumes as specified to compensate HRF delay =====')
    runEndIdx = len(np.unique(fmri.index.get_level_values(level=1)))
    fmri = fmri.drop(index=np.arange(shiftTR),level=1) 
    label = labelOrg.drop(index=np.arange(runEndIdx-shiftTR,runEndIdx),level=1)
    
    # remove outliers (voxel)
    print('===== Remove outliers in voxel dimension =====')
    if outlierMetric == 'percentSignal': # only percentSignal is implemented in this version
        
        # run-wise outlier detection
        runList = fmri.index.get_level_values(runLevel).unique()
        maskIdx = pd.Series([False] * len(fmri.columns), fmri.columns)    
        for runIdx in runList:
            tmp = fmri.loc[pd.IndexSlice[runIdx,:],:]  
            tmp = (tmp - tmp.mean(axis=0))/tmp.mean(axis=0)
            maskIdx = maskIdx | np.any(tmp.abs() > outlierThrs, axis=0)

        outlierVoxelIdx = fmri.columns.get_level_values(voxLevel)[maskIdx]
        fmri = fmri.drop(columns=outlierVoxelIdx,level=1)
        stat = stat.drop(index=outlierVoxelIdx,level=1)

        # report the number of voxels removed as outliers
        print('%d voxels were removed as outliers' % sum(maskIdx))
    else:
        print('other outlier method has not been implemented')

    # detrending
    print('===== Detrend (linear) =====')
    runList = fmri.index.get_level_values(runLevel).unique()
    for runIdx in runList:
        tmp = fmri.loc[pd.IndexSlice[runIdx,:],:]
        m = tmp.mean(axis=0)
        tmp = pd.DataFrame(ssignal.detrend(tmp, axis=0, type='linear'),
                index=tmp.index, columns=tmp.columns)
        if not detrendWithDemean:
            tmp = tmp + m
            print('mean added')

        fmri.loc[tmp.index, tmp.columns] = tmp

    #
    # signal extraction loop
    #

    # baseline period to convert signal into percent signal change
    baselinePeriodSec = 1 # in second
    baselinePeriodPoint = int(baselinePeriodSec/TR) # in second / TR = points
    baselinePeriod = np.arange(0,baselinePeriodPoint)

    # drop prerest period (supposed to be labeled with 0) 
    fmri = fmri.drop(index=0,level=trialLevel)
    label = label.drop(index=0,level=trialLevel)

    # trial level normalization using baselinePeriod
    # use the first second of each trial as the baseline for percent signal change
    fmri1 = pd.DataFrame(data=None, index=None, columns=None, dtype=None, copy=False)
    for gName, gX in fmri.groupby(level=['run','trial']):
        gXmat = np.array(gX)
        m = gXmat[baselinePeriod,:].mean(axis=0)
        trialPSC = (gXmat-m)/m            
        gXn = pd.DataFrame(trialPSC, index=gX.index, columns=gX.columns) # convert to trial-wise PSC

        fmri1 = pd.concat([fmri1, gXn],axis=0)

    # get number of feature
    nFeature = fmri1.shape[1]

    # extract min trial length
    trialVolDiffSet = np.diff(np.array(fmri1.index.get_level_values(trialVolLevel)))
    minTrialLength = np.nanmin(np.abs(trialVolDiffSet[(trialVolDiffSet!=1)&(trialVolDiffSet!=-(prerestVolLength-1))])) + 1

    #
    # voxel selection by latency group
    #

    # calculating voxel group split
    # evenly split within the available number of voxels 
    # (residuals are assigned each group from the earliest group)

    if nFeature < nLatencyGroup:
        raise ValueError(f'too few voxels for {nLatencyGroup}-way split: nFeature={nFeature}')

    q, rem = divmod(nFeature, nLatencyGroup)
    sizes = np.full(nLatencyGroup, q, dtype=int)
    sizes[:rem] += 1

    edges = np.r_[0, np.cumsum(sizes)]
    voxGroupStartList = edges[:-1]
    voxGroupEndList = edges[1:]

    # checking monotonic increase of voxel number and there are no empty sets
    voxGroupStartList = np.asarray(voxGroupStartList, dtype=int)
    voxGroupEndList = np.asarray(voxGroupEndList, dtype=int)

    if np.any(voxGroupEndList <= voxGroupStartList):
        raise ValueError(f'invalid voxel groups: start={voxGroupStartList}, end={voxGroupEndList}')
    
    # check difference in voxel numbers between each group is not greater than 1
    groupSizes = voxGroupEndList - voxGroupStartList
    if np.max(groupSizes) - np.min(groupSizes) > 1:
        raise ValueError(f'voxel groups are not split as even as possible: groupSizes={groupSizes}')

    print('===== selected voxel range (%s-split as even as possible) =====' % nLatencyGroup)
    print(voxGroupStartList)
    print(voxGroupEndList)
    print('===== number of voxels for each group =====')
    print(voxGroupEndList - voxGroupStartList)

    #
    # HRF latency definition
    #

    #################################################################################
    # no category and CV loop is performed to determine latency-stratified HRF groups
    # because the same voxel grouping should be used consistently 
    # to compare with decoding latency (2026/03/16 by YM)
    #################################################################################
    
    ## convert tList into physical time
    tList = np.arange(0,minTrialLength)    
    tList = tList * TR

    volStart = 0
    volEnd = volStart + minTrialLength
    volIdx = 0

    print("vol idx = %d, vol = %d" % (volIdx, volStart))

    # extract data and label chunk with the same timing from the beginning of the trial
    fmri2 = fmri1.loc[pd.IndexSlice[:,:,:,np.arange(volStart, volEnd)],:] 
    label2 = label.loc[pd.IndexSlice[:,:,:,np.arange(volStart, volEnd)],:]

    # trial extraction for both target categories
    X = fmri2.loc[np.any(label2[targetLabelList]>0, axis=1),:]
    y = label2.loc[np.any(label2[targetLabelList]>0, axis=1),:]

    # convert into numpy array
    X = np.array(X)
    y = np.array(y)
    sv = np.array(stat)

    X = X.reshape([int(X.shape[0]/minTrialLength), int(minTrialLength), X.shape[1]])
    y = y.reshape([int(y.shape[0]/minTrialLength), int(minTrialLength), y.shape[1]])

    # change axis
    X = X.transpose(1,2,0)

    # apply smoothing
    nSmoothWin = nVolWindow*2+1
    smoothWin = np.ones(nSmoothWin)/nSmoothWin
    XSmoothed = np.zeros((X.shape[0]-nSmoothWin+1, X.shape[1], X.shape[2]))

    for trialIdx in range(0,X.shape[2]):
        for voxelIdx in range(0,X.shape[1]):
            XSmoothed[:,voxelIdx,trialIdx] = np.convolve(X[:,voxelIdx,trialIdx], smoothWin, mode='valid')

    # compensate smoothing window in time
    if nVolWindow > 0:
        tList_preSmooth = tList
        tList = tList[nVolWindow:-nVolWindow]
    else:
        tList_preSmooth = tList

    # trial average (without t-shift)
    XSmoothedTrialMean = np.mean(XSmoothed, axis=2)
    
    # L2 norm normalization
    XSmoothedTrialMeanL2norm = XSmoothedTrialMean/np.linalg.norm(XSmoothedTrialMean, ord=2, axis=0)

    # the first max point is taken but this is OK because HRF is sorted by "latency"
    maxIdx = np.argmax(XSmoothedTrialMean,axis=0)
    sortIdx = np.argsort(maxIdx, kind='mergesort')
    Xpeaksorted = XSmoothedTrialMean[:,sortIdx]

    # the first max point is taken but this is OK because HRF is sorted by "latency"
    maxIdxL2norm = np.argmax(XSmoothedTrialMeanL2norm,axis=0)
    sortIdxL2norm = np.argsort(maxIdxL2norm, kind='mergesort')
    XpeaksortedL2norm = XSmoothedTrialMeanL2norm[:,sortIdxL2norm]

    # Check for ties in the HRF maximum across time points, 
    # since peak latency is defined by the maximum.
    col_max = np.max(XSmoothedTrialMean, axis=0)
    is_at_max_exact = (XSmoothedTrialMean == col_max[np.newaxis, :])
    n_max_exact = is_at_max_exact.sum(axis=0)
    has_tie_exact = n_max_exact >= 2

    if np.any(has_tie_exact):
        tie_vox_idx = np.where(has_tie_exact)[0]
        print(f'Detect ties of max HRF values for latency sort: #vox with ties = {len(tie_vox_idx)} / {XSmoothedTrialMean.shape[1]}')
    else:
        print('Detect ties of max HRF values for latency sort: no ties found')

    latencySortIdx = sortIdx

    # plotting sorted HRF (just to check all voxel sorted HRF color map) only L2 norm

    x_edges = np.r_[tList - TR/2, tList[-1] + TR/2]
    y_edges = np.arange(XpeaksortedL2norm.shape[1] + 1) - 0.5
    
    # L2 normalized sorted
    fig, ax = plt.subplots(1,1)
    hrfmap = ax.pcolor(x_edges,y_edges,XpeaksortedL2norm.T) 
    fig.colorbar(hrfmap, ax=ax)

    ax.set_aspect('auto')
    ax.set_xlabel('Time [s]')
    ax.set_ylabel('Voxel index (sorted)')
    ax.set_xlim(-1,9)
    ax.set_ylim(-1,401)

    resultTitle = "%s_%s_nVolWin%s%s_winAvr%s_sortedHRF_L2norm_categoryAvr_allVox%s" \
        % (sbjID, '_vs_'.join(targetLabelList), nVolWindow, timeWindowDirection, timeWindowMode, nFeature)
    ax.set_title(resultTitle,fontsize=8)

    # summary plot
    saveFigFormat = 'pdf'
    saveFigFileName = savePath + resultTitle + '.' + saveFigFormat
    plt.savefig(saveFigFileName,format=saveFigFormat)

    plt.close(fig)

    #### checking passed: compHRF and decode matches at this point 2026/03/16 by YM

    for voxGroupStartIdx, voxGroupStart  in enumerate(voxGroupStartList):
        voxGroupEnd = voxGroupEndList[voxGroupStartIdx]

        print('\n===== voxel group %d to %d =====' % (voxGroupStart, voxGroupEnd))

        # loading decoding result
        decResFileName = decResPath + "/%s_%s_nVolWin%s%s_winAvr%s_latOrderVox%sto%s.npz" \
            % (sbjID, '_vs_'.join(targetLabelList), nVolWindow, timeWindowDirection, timeWindowMode, voxGroupStart, voxGroupEnd)

        with np.load(decResFileName) as decRes:
            decTime = decRes['tList']
            decTestPred = decRes['cvTestPredMat']
            decScoreMat = decRes['cvTestScoreMat']
            decWeightMat = decRes['cvTrainCoefMat']

        if len(tList) != len(decTime):
            raise ValueError("Length mismatch between tList and decTime")
        if not (tList == decTime).all():
            raise ValueError("Time vectors differ")
        print("Time vectors match and have length %d" % len(tList))

        # prepare results to compare
        decScore = decScoreMat.mean(axis=0)

        XpeaksortedVoxGroup = Xpeaksorted[:,voxGroupStart:voxGroupEnd]
        XpeaksortedL2normVoxGroup = XpeaksortedL2norm[:,voxGroupStart:voxGroupEnd]

        HRFpeakSortedVoxGroupMean = XpeaksortedVoxGroup.mean(axis=1)
        HRFpeakSortedVoxGroupStd = XpeaksortedVoxGroup.std(axis=1, ddof=1)
        
        #
        # plotting result comparison
        #
        fig0, ax0 = plt.subplots()
        fig0.subplots_adjust(right=0.7)

        tMaxDecScore = np.argmax(decScore)

        ax1 = ax0.twinx()

        for ax in (ax0, ax1):
            ax.spines['top'].set_visible(False)

        p0, = ax0.plot(decTime, decScore, 'r-')
        p1, = ax1.plot(tList, HRFpeakSortedVoxGroupMean,'b-')
        
        ax0.set_xlabel("Time [s]")

        ax0.set_ylabel("Decoding accuracy")
        ax1.set_ylabel("HRF average over trial and voxel [%d, %d]" % (voxGroupStart,voxGroupEnd))

        ax0.yaxis.label.set_color(p0.get_color())
        ax1.yaxis.label.set_color(p1.get_color())

        # scale control

        ax0Base = 0.5
        ax0Min = 0.4
        ax0Max = np.max(decScore) 
    
        ax1Base = 0
        ax1Max = np.max(HRFpeakSortedVoxGroupMean)

        scaleFactor01 = (ax1Max - ax1Base)/(ax0Max - ax0Base)
        scaleFactor10 = (ax0Max - ax0Base)/(ax1Max - ax1Base)

        ax1Max2 = ax1Max*2.5
        ax1Min = ax1Base - (ax0Base - ax0Min) * scaleFactor01    
        ax0Max2 = ax0Max + (ax1Max2 - ax1Max) * scaleFactor10
    
        ax0.set_ylim(ax0Min, ax0Max2)
        ax1.set_ylim(ax1Min, ax1Max2)


        for ax in (ax0, ax1):
            ax.set_xlim(-1,8)

        testSampleSize = decTestPred.shape[0]
        chanceRate, nChance = bichance(testSampleSize, statClassProb, statAlpha, statSide)

        ax0.hlines(ax0Base, -1, 8,linestyle='--', color='k', linewidth=1) # asymptotic chance
        ax0.hlines(chanceRate, -1, 8,linestyle='--', color='gray', linewidth=1) # statistical chance

        # result summary
        resultTitle = "%s_%s_nVolWin%s%s_winAvr%s_compHRF_categoryAvr_latOrderVox%sto%s" \
            % (sbjID, '_vs_'.join(targetLabelList), nVolWindow, timeWindowDirection, timeWindowMode, voxGroupStart, voxGroupEnd)
        plt.title(resultTitle,fontsize=8)

        resultTitleBase = resultTitle # to avoid to be overwritten (2026/03/15 by YM)

        # summary plot
        saveFigFormat = 'pdf'
        saveFigFileName = savePath + resultTitle + '.' + saveFigFormat
        plt.savefig(saveFigFileName,format=saveFigFormat)

        plt.close(fig0)

        #
        # output peak sorted image
        #

        # 1st arguments for pcolor are the edges of the grid, so we need to add half of TR to both ends of tList to make the grid centered on the time points.
        # 2nd arguments for pcolor are the edges of the grid, so we need to add 0.5 to both ends of voxel index to make the grid centered on the voxel indices.
        x_edges = np.r_[tList - TR/2, tList[-1] + TR/2]
        y_edges = np.arange(XpeaksortedL2normVoxGroup.shape[1] + 1) - 0.5

        # L2 normalized sorted
        fig, ax = plt.subplots(1,1)
        hrfmap = ax.pcolor(x_edges,y_edges,XpeaksortedL2normVoxGroup.T) 
        fig.colorbar(hrfmap, ax=ax)

        ax.set_aspect('auto')
        ax.set_xlabel('Time [s]')
        ax.set_ylabel('Voxel index (sorted)')
        ax.set_xlim(-1,9)
        ax.set_ylim(-1,101)

        resultTitle = "%s_%s_nVolWin%s%s_winAvr%s_sortedHRF_L2norm_categoryAvr_latOrderVox%sto%s" \
            % (sbjID, '_vs_'.join(targetLabelList), nVolWindow, timeWindowDirection, timeWindowMode, voxGroupStart, voxGroupEnd)
        ax.set_title(resultTitle,fontsize=8)

        # summary plot
        saveFigFormat = 'pdf'
        saveFigFileName = savePath + resultTitle + '.' + saveFigFormat
        plt.savefig(saveFigFileName,format=saveFigFormat)

        plt.close(fig)

        #
        # calculate cross-correlation lag between decoding score and HRF (trial-averaged for each voxel)
        #
        
        if not len(decScore) == XpeaksortedVoxGroup.shape[0]:
            raise ValueError('length of decScore and number of time points in XpeaksortedVoxGroup must be the same for cross-correlation calculation')
        
        # ===== paged plotting (all voxels) =====
        panels_per_page = 30
        ncols = 6
        nrows = int(np.ceil(panels_per_page / ncols))
        subDir = 'voxelCorrCheck'

        def _start_new_page():
            fig, axes = plt.subplots(nrows, ncols, figsize=(16, 10), sharex=True, sharey=True)
            return fig, np.ravel(axes)

        def _save_and_close_page(fig, axes, used_panels, page_i):
            # delete remaining subplots
            for jj in range(used_panels, len(axes)):
                axes[jj].axis("off")

            fig.suptitle(f"{resultTitle}  (page {page_i:03d})", fontsize=10)

            out_pdf = os.path.join(
                savePath, subDir,
                f"{resultTitleBase}_allVoxelWave_page{page_i:03d}.pdf"
            )
            # make directory if not exists
            if not os.path.exists(os.path.dirname(out_pdf)):
                os.makedirs(os.path.dirname(out_pdf))

            fig.tight_layout(rect=[0, 0, 1, 0.96])
            fig.savefig(out_pdf, format="pdf")
            plt.close(fig)

        def _save_and_close_page_cc(fig, axes, used_panels, page_i):
            # delete remaining subplots
            for jj in range(used_panels, len(axes)):
                axes[jj].axis("off")

            fig.suptitle(f"{resultTitle}  (page {page_i:03d})", fontsize=10)

            out_pdf = os.path.join(
                savePath, subDir, 
                f"{resultTitleBase}_allVoxelWave_cc_page{page_i:03d}.pdf"
            )
            # make directory if not exists
            if not os.path.exists(os.path.dirname(out_pdf)):
                os.makedirs(os.path.dirname(out_pdf))

            fig.tight_layout(rect=[0, 0, 1, 0.96])
            fig.savefig(out_pdf, format="pdf")
            plt.close(fig)

        invalid_count_centerpeak = 0
        invalid_voxel_mask_centerpeak = np.zeros(XpeaksortedVoxGroup.shape[1], dtype=bool)  # add

        page_i = 1
        panel_i = 0

        page_i_cc = 1
        panel_i_cc = 0

        # make the first page
        fig_page, axes_page = _start_new_page()
        fig_page_cc, axes_page_cc = _start_new_page()

        cc_lag_point = np.arange(-(len(tList) - 1), (len(tList) - 1) + 1, dtype=int)
        cc_lag_time = cc_lag_point*TR

        trialCcLag = np.zeros(XpeaksortedVoxGroup.shape[1])
        trialCcLag_first = np.zeros(XpeaksortedVoxGroup.shape[1])
        trialCcLag_last = np.zeros(XpeaksortedVoxGroup.shape[1])
        for idx in range(0, XpeaksortedVoxGroup.shape[1]):
            trialCc = np.correlate(decScore-decScore.mean(), XpeaksortedVoxGroup[:,idx]-XpeaksortedVoxGroup[:,idx].mean(),'full')
        
            # the following code blocks are implemented to treat multiple peak conditions in cross-correlation
            ccMaxIdx = np.flatnonzero(trialCc == np.max(trialCc))

            trialCcLag_first[idx] = ccMaxIdx[0] - (len(XpeaksortedVoxGroup[:,idx]) - 1)
            trialCcLag_last[idx] = ccMaxIdx[-1] - (len(XpeaksortedVoxGroup[:,idx]) - 1)

            if len(ccMaxIdx) > 1:
                print('number of peaks found in CC: %d' % len(ccMaxIdx))
                print('WARNING: multiple peaks found in cross-correlation function.')
                print('check the gap between peaks very carefully')
                print('ccMaxIdx: %s' % ccMaxIdx)

                # proceed with the center of multiple peaks if they are consecutive, otherwise treat it as invalid
                if np.all(np.diff(ccMaxIdx) == 1):
                    print('center of multiple consecutive peaks is taken as the lag for this implementation')
                    trialCcLag[idx] = (trialCcLag_first[idx] + trialCcLag_last[idx]) / 2
                else:
                    print('multiple peaks are not consecutive, so the lag is treated as invalid and set to NaN')
                    trialCcLag[idx] = np.nan

            elif len(ccMaxIdx) == 1:
                trialCcLag[idx] = trialCc.argmax() - (len(XpeaksortedVoxGroup[:,idx]) - 1)
            
            trialCcLag[idx] = trialCcLag[idx]*TR
            trialCcLag_first[idx] = trialCcLag_first[idx]*TR
            trialCcLag_last[idx] = trialCcLag_last[idx]*TR

            if trialCcLag[idx] != trialCcLag_first[idx]:
                print('\n')
                print('######################################################################################')
                print('WARNING: there could be multiple max ties in cross-correlation function for voxel %d' % idx)
                print('######################################################################################')
                print('\n')

            x = decScore.astype(float).copy()
            y = XpeaksortedVoxGroup[:, idx].astype(float).copy()

            x = x - x.mean()
            y = y - y.mean()

            x = x/np.abs(x).max()
            y = y/np.abs(y).max()

            is_valid_center, dec_peak_t_center, dec_peak_idx_list = _is_peak_center_valid_after_shift(decScore, trialCcLag[idx], tList)
            if not is_valid_center:
                invalid_count_centerpeak += 1
                invalid_voxel_mask_centerpeak[idx] = True  # added

            minValidLag_center = dec_peak_t_center - np.max(tList)
            maxValidLag_center = dec_peak_t_center - np.min(tList)

            # subplot
            ax = axes_page[panel_i]
            panel_i += 1

            ax_cc = axes_page_cc[panel_i_cc]
            panel_i_cc += 1

            if is_valid_center:
                col_dec_center = "tab:red"
                col_hrf = "tab:blue"
                ttl_col = "k"
                frame_col = None
                add_txt = 'center:OK'
            elif (not is_valid_center):
                # invalid: 
                col_dec_center = "tab:orange"
                col_hrf = "tab:purple"
                ttl_col = "crimson"
                frame_col = "crimson"
                add_txt = 'center:NG'

            ax.plot(tList - trialCcLag[idx], x, ".-", color=col_dec_center, linewidth=0.8, markersize=2)
            ax.plot(tList, y, ".-", color=col_hrf, linewidth=0.8, markersize=2)
            ax.axvline(tList.min(), color="k", linewidth=0.5, alpha=0.4)
            ax.axvline(tList.max(), color="k", linewidth=0.5, alpha=0.4)
            ax.axvline(dec_peak_t_center - trialCcLag[idx], color="r", linewidth=0.5, alpha=0.4)
            ax.set_title(f"vox {idx} | lag={trialCcLag[idx]:.3f}s | {add_txt}", fontsize=8, color=ttl_col)

            ax_cc.plot(cc_lag_time, trialCc, ".-", color=col_dec_center, linewidth=0.8, markersize=2)
            ax_cc.axvline(0, color="k", linewidth=0.5, alpha=0.3)
            ax_cc.axvline(minValidLag_center, color="g", linewidth=0.5, alpha=0.8)
            ax_cc.axvline(maxValidLag_center, color="g", linewidth=0.5, alpha=0.8)
            ax_cc.axvline(trialCcLag[idx], color="tab:red", linewidth=0.5, alpha=0.9, linestyle='-')
            ax_cc.set_title(f"vox {idx} | lag={trialCcLag[idx]:.3f} | {add_txt}", fontsize=8, color=ttl_col)

            if frame_col is not None:
                for sp in ax.spines.values():
                    sp.set_edgecolor(frame_col)
                    sp.set_linewidth(2.0)

            if frame_col is not None:
                for sp in ax_cc.spines.values():
                    sp.set_edgecolor(frame_col)
                    sp.set_linewidth(2.0)

            # save and go next page
            if panel_i >= panels_per_page:
                _save_and_close_page(fig_page, axes_page, panel_i, page_i)
                page_i += 1
                panel_i = 0
                fig_page, axes_page = _start_new_page()

            if panel_i_cc >= panels_per_page:
                _save_and_close_page_cc(fig_page_cc, axes_page_cc, panel_i_cc, page_i_cc)
                page_i_cc += 1
                panel_i_cc = 0
                fig_page_cc, axes_page_cc = _start_new_page()

        # save the last page
        if panel_i > 0:
            _save_and_close_page(fig_page, axes_page, panel_i, page_i)

        if panel_i_cc > 0:
            _save_and_close_page_cc(fig_page_cc, axes_page_cc, panel_i_cc, page_i_cc)

        print(f"all-voxel paged plots saved. invalid voxels (center peak): {invalid_count_centerpeak} / {XpeaksortedVoxGroup.shape[1]}")

        if np.array_equal(trialCcLag, trialCcLag_first):
            print('trialCc: the first peak and the center peak is all equal. thus there is only a single peak')
        else:
            print('WARNING: there could be multiple peaks in cross-correlation function')

        invalid_voxel_idx_centerpeak = np.flatnonzero(invalid_voxel_mask_centerpeak)  # add
        valid_voxel_mask_centerpeak = ~invalid_voxel_mask_centerpeak
        trialCcLag_valid_centerpeak = trialCcLag[valid_voxel_mask_centerpeak]  # add for histogram

        bins = np.arange(-8-TR/2,8+TR,TR) # shift bin edges by half a TR to center the zero-lag bin at x = 0 (2026/12/16 YM)        

        #
        # plotting histogram (center peak to cope with multiple peak conditions)
        #
        
        fig1, axHist = plt.subplots(1,1)
        n_centerpeak, b_centerpeak, p_centerpeak = axHist.hist(trialCcLag_valid_centerpeak, bins, edgecolor='black', linewidth=0.5)
        axHist.set_xlabel('CC lag (center dec peak valid only) [s] (decoding faster <- -> HRF faster)')
        axHist.set_ylabel('# of voxels')
        axHist.set_title(resultTitle, fontsize=8)

        ymax = int(np.ceil(np.max(n_centerpeak)))
        axHist.set_ylim(0, ymax)
        axHist.set_yticks(np.arange(0, ymax + 5, 2))
        axHist.grid(True, axis='y', which='major', linestyle='--', linewidth=0.6, alpha=0.6)
    
        axHist.vlines(0,0,np.max(n_centerpeak),linestyle='-',color='k', linewidth=1)
        axHist.vlines(trialCcLag_valid_centerpeak.mean(),0,np.max(n_centerpeak),linestyle='-.', color='red', linewidth=1)
        axHist.set_xlim(-8.8, 8.8)

        meanStr1 = 'voxel-wise-HRF (center dec peak valid only): %g' % trialCcLag_valid_centerpeak.mean()
        axHist.text(trialCcLag_valid_centerpeak.mean(), np.max(n_centerpeak), meanStr1, fontsize=8, horizontalalignment='right', verticalalignment='top', rotation=90, color='red')

        resultTitle = "%s_%s_nVolWin%s%s_winAvr%s_compHRF_categoryAvr_ccLagHist_latOrderVox%sto%s_valid_decCenterPeak" \
            % (sbjID, '_vs_'.join(targetLabelList), nVolWindow, timeWindowDirection, timeWindowMode, voxGroupStart, voxGroupEnd)
        plt.title(resultTitle,fontsize=8)

        saveFigFormat = 'pdf'
        saveFigFileName = savePath + resultTitle + '.' + saveFigFormat
        plt.savefig(saveFigFileName,format=saveFigFormat)

        plt.close(fig1)
    
        #
        # save variable list
        #

        saveVarStrList = ['tList', 'decTime', 'decScore',
                            'HRFpeakSortedVoxGroupMean', 'HRFpeakSortedVoxGroupStd',
                            'Xpeaksorted',
                            'XpeaksortedL2norm','X','XSmoothed',
                            'sortIdxL2norm','XSmoothedTrialMeanL2norm',
                            'XSmoothedTrialMean',
                            'latencySortIdx',
                            'XpeaksortedVoxGroup',
                            'XpeaksortedL2normVoxGroup',
                            'trialCcLag_valid_centerpeak', 'invalid_voxel_mask_centerpeak', 'invalid_voxel_idx_centerpeak',
                            'trialCcLag', 'bins',
                            'n_centerpeak', 'b_centerpeak', 'p_centerpeak',
                            ]
        
        saveVarDict = {saveVarStr:globals()[saveVarStr] for saveVarStr in saveVarStrList}

        # save specified variables as npz format
        saveFileName = savePath + resultTitleBase + '.npz'

        np.savez(saveFileName, **saveVarDict)

    # done
