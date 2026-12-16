# compHRFLatencyGroup_signFlip.py ---  compute a hemodynamic response function from a series of fMRI signals (only for superordinate categories) for latency-stratified analysis and corresponding sign-flip permutation HRF for null distribution
#
# This script is originally written by Yoichi Miyawaki (yoichi.miyawaki@{nih.gov, uec.ac.jp})
#

import pandas as pd
import numpy as np
import scipy.signal as ssignal
import json as js
import sys, os, re, argparse

import matplotlib.pyplot as plt

p = argparse.ArgumentParser()
p.add_argument('-sbjDir', '--sbjDirID', type=str, required=True)
p.add_argument('-sbj', '--sbjID', type=str, required=True)
p.add_argument('-nw', '--nVolWindow', type=int, required=False, default=3)
p.add_argument('-ot', '--outlierThrs', type=int, required=False, default=1)
p.add_argument('-sts', '--statThrsPstr', type=str, required=False, default=0.001)
p.add_argument('-npv', '--nPreselectVoxel', type=str, required=False, default=400)
p.add_argument('-nlg', '--nLatencyGroup', type=int, required=False,default=4)
p.add_argument('-roi', '--roiStr', type=str, required=False, default='HVC')

# sign flip permutation options
p.add_argument('-shfl_s', '--shuffleSeedStart', type=int, required=False, default=0)
p.add_argument('-shfl_e', '--shuffleSeedEnd', type=int, required=False, default=0)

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

    # sign-flip permutation options
    shuffleSeedStart = args.shuffleSeedStart
    shuffleSeedEnd = args.shuffleSeedEnd
    
    # loading dataset and parameters
    expPath = '../'
    maskSubDir = 'mask_intact_vs_scramble_tstat_onesided_p%s_clusterNN1vx40_GlasserMasked/' % statThrsPstr
    resultDir = 'results/%s/result.thrs%dp/' % (sbjDirID, outlierThrs)
    dataPath = os.path.join(expPath, 'preprocessed', sbjDirID, 'dataset', maskSubDir)

    anatMaskOption = '_indvGM'

    savePath = os.path.join(expPath, resultDir, maskSubDir, 
                            'compHRF%s/%s/voxel.top%s.latencyEvenSplit/super.postTrialNorm.categoryAvr.stdTrial.shuffle/'
                            % (anatMaskOption, roiStr, nPreselectVoxel))

    datasetFileName = os.path.join(dataPath, '%s_func_anat%s_dataset.hdf5' % (sbjID, anatMaskOption))
    paramFileName = os.path.join(dataPath, '%s_func_anat%s_dataset.json' % (sbjID, anatMaskOption))

    decResPath = os.path.join(expPath, resultDir, maskSubDir, 
                                'decode%s/%s/voxel.top%s.latencyEvenSplit/super.postTrialNorm/'
                                % (anatMaskOption, roiStr, nPreselectVoxel))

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

    # amount of shift TR (not necessary for time-resolved decoding)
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
        raise ValueError(f'too few voxels for {nLatencyGroup}-way split: nVoxAvail={nFeature}')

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

    # extract subject ID number from sbjID string to use it for random seed generation
    sbjIdxNum = int(re.search(r'S(\d+)', sbjID).group(1))
    print(f'\nExtracted subject index number: {sbjIdxNum} from sbjID: {sbjID}\n')

    #################################################################
    # no category loop is performed for each category label
    # because the same voxel grouping should be used consistently
    # to compare with decoding latency
    #################################################################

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
    XSmoothedTrialMean = np.mean(XSmoothed, axis=2) # average across trials
    XSmoothedVoxelMean = np.mean(XSmoothed, axis=1) # average across voxels

    # the first max point is taken but this is OK because HRF is sorted by "latency"
    maxIdx = np.argmax(XSmoothedTrialMean,axis=0)
    sortIdx = np.argsort(maxIdx, kind='mergesort')
    Xpeaksorted = XSmoothedTrialMean[:,sortIdx]

    # tie detection for latency sort
    col_max = np.max(XSmoothedTrialMean, axis=0)
    is_at_max_exact = (XSmoothedTrialMean == col_max[np.newaxis, :])
    n_max_exact = is_at_max_exact.sum(axis=0)
    has_tie_exact = n_max_exact >= 2

    if np.any(has_tie_exact):
        tie_vox_idx = np.where(has_tie_exact)[0]
        print(f'Detect ties for latency sort: #vox with ties = {len(tie_vox_idx)} / {XSmoothedTrialMean.shape[1]}')
    else:
        print('Detect ties for latency sort: no ties found')

    latencySortIdx = sortIdx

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

    XpeaksortedVoxGroup = Xpeaksorted[:,voxGroupStart:voxGroupEnd] # already averaged over trials

    orgVoxIdxInGroup = latencySortIdx[voxGroupStart:voxGroupEnd]
    XSmoothedInGroup = XSmoothed[:,orgVoxIdxInGroup,:] # extract data using the original voxel indices in the group (not averaged over trials)

    XSmoothedInGroupVoxelMean = XSmoothedInGroup.mean(axis=1) # this is the source data of trial sign flipping

    nTimeInGroup, nTrialInGroup = XSmoothedInGroupVoxelMean.shape

    for shuffleSeed in range(shuffleSeedStart, shuffleSeedEnd):

        # random seed for reproducibility
        thisSeed = shuffleSeed + 10000*voxGroupStartIdx + 100000*sbjIdxNum # to use different seeds for different latency groups and subjects
        rng = np.random.RandomState(thisSeed)

        # generate sign flip pattern
        signFlipPattern = rng.choice([-1, 1], size=(nTrialInGroup,1))

        # apply sign flip to the data
        XSmoothedInGroupVoxelMeanSignFlipped = XSmoothedInGroupVoxelMean * signFlipPattern.T

        # compute mean across trials for the shuffled data
        HRFmeanForInGroupVoxelTrialSignFlipped = np.mean(XSmoothedInGroupVoxelMeanSignFlipped, axis=1)
        HRFstdForInGroupVoxelTrialSignFlipped = np.std(XSmoothedInGroupVoxelMeanSignFlipped, axis=1, ddof=1)
        HRFtvalForInGroupTrialSignFlipped = HRFmeanForInGroupVoxelTrialSignFlipped / (HRFstdForInGroupVoxelTrialSignFlipped / np.sqrt(nTrialInGroup))

        # store the sign-flipped mean and std HRF as 2D array (time x shuffle) for later comparison
        if shuffleSeed == shuffleSeedStart:
            signFlipPatternAll = signFlipPattern # store the sign flip pattern for each shuffle
            HRFmeanForInGroupVoxelTrialSignFlippedAll = HRFmeanForInGroupVoxelTrialSignFlipped[:, None] # add shuffle dimension
            HRFstdForInGroupVoxelTrialSignFlippedAll = HRFstdForInGroupVoxelTrialSignFlipped[:, None] # add shuffle dimension
            HRFtvalForInGroupTrialSignFlippedAll = HRFtvalForInGroupTrialSignFlipped[:, None] # add shuffle dimension

            usedSeedAll = np.array([thisSeed], dtype=np.int64)
        else:
            signFlipPatternAll = np.concatenate((signFlipPatternAll, signFlipPattern), axis=1)
            HRFmeanForInGroupVoxelTrialSignFlippedAll = np.concatenate((HRFmeanForInGroupVoxelTrialSignFlippedAll, HRFmeanForInGroupVoxelTrialSignFlipped[:, None]), axis=1)
            HRFstdForInGroupVoxelTrialSignFlippedAll = np.concatenate((HRFstdForInGroupVoxelTrialSignFlippedAll, HRFstdForInGroupVoxelTrialSignFlipped[:, None]), axis=1)
            HRFtvalForInGroupTrialSignFlippedAll = np.concatenate((HRFtvalForInGroupTrialSignFlippedAll, HRFtvalForInGroupTrialSignFlipped[:, None]), axis=1)

            usedSeedAll = np.concatenate((usedSeedAll, np.array([thisSeed], dtype=np.int64)), axis=0)

    # non-sign-flipped mean HRF across trials for comparison
    HRFmeanForInGroupVoxelTrial = XSmoothedInGroupVoxelMean.mean(axis=1)
    HRFstdForInGroupVoxelTrial = XSmoothedInGroupVoxelMean.std(axis=1, ddof=1)
    HRFtvalForInGroupTrial = HRFmeanForInGroupVoxelTrial / (HRFstdForInGroupVoxelTrial / np.sqrt(nTrialInGroup))

    #
    # plotting result comparison
    #
    fig0, ax0 = plt.subplots()

    hrf_baseline = 0

    ax0.plot(tList, HRFmeanForInGroupVoxelTrialSignFlippedAll,linewidth=0.5)
    ax0.plot(tList, HRFmeanForInGroupVoxelTrial,'r-',linewidth=1.5)

    ax0.set_xlabel("Time [s]")
    ax0.set_ylabel("HRF average over voxel then trial (original and sign-flipped)")
    
    ax0.hlines(hrf_baseline, -1, 8,linestyle='-.', color='k', linewidth=1)

    # result summary
    resultTitle = "%s_%s_nVolWin%s%s_winAvr%s_compHRF_categoryAvr_latOrderVox%sto%s_signFlip" \
        % (sbjID, '_vs_'.join(targetLabelList), nVolWindow, timeWindowDirection, timeWindowMode, voxGroupStart, voxGroupEnd)
    plt.title(resultTitle,fontsize=8)

    # summary plot
    saveFigFormat = 'pdf'
    saveFigFileName = savePath + resultTitle + '.' + saveFigFormat
    plt.savefig(saveFigFileName,format=saveFigFormat)
    plt.close(fig0)

    fig1, ax1 = plt.subplots()

    t_baseline = 0

    ax1.plot(tList, HRFtvalForInGroupTrialSignFlippedAll,linewidth=0.5)
    ax1.plot(tList, HRFtvalForInGroupTrial,'r-',linewidth=1.5)

    ax1.set_xlabel("Time [s]")
    ax1.set_ylabel("HRF t-values for trials (original and sign-flipped)")
    
    ax1.hlines(t_baseline, -1, 8,linestyle='-.', color='k', linewidth=1)

    # result summary
    resultTitle = "%s_%s_nVolWin%s%s_winAvr%s_tval_categoryAvr_latOrderVox%sto%s_signFlip" \
        % (sbjID, '_vs_'.join(targetLabelList), nVolWindow, timeWindowDirection, timeWindowMode, voxGroupStart, voxGroupEnd)
    plt.title(resultTitle,fontsize=8)

    # summary plot
    saveFigFormat = 'pdf'
    saveFigFileName = savePath + resultTitle + '.' + saveFigFormat
    plt.savefig(saveFigFileName,format=saveFigFormat)
    plt.close(fig1)

    #
    # save variable list
    #

    saveTitleBase = "%s_%s_nVolWin%s%s_winAvr%s_compHRF_categoryAvr_latOrderVox%sto%s_signFlip" \
            % (sbjID, '_vs_'.join(targetLabelList), nVolWindow, timeWindowDirection, timeWindowMode, voxGroupStart, voxGroupEnd)

    saveVarStrList = ['tList', 'tList_preSmooth','nTrialInGroup',
                    'X','XSmoothed',
                    'XSmoothedTrialMean','XSmoothedVoxelMean',
                    'Xpeaksorted',
                    'latencySortIdx',
                    'XpeaksortedVoxGroup',
                    'voxGroupStartList','voxGroupEndList',
                    'orgVoxIdxInGroup',
                    'XSmoothedInGroup',
                    'XSmoothedInGroupVoxelMean',
                    'signFlipPatternAll', 'usedSeedAll',
                    'HRFmeanForInGroupVoxelTrialSignFlippedAll', 'HRFstdForInGroupVoxelTrialSignFlippedAll','HRFtvalForInGroupTrialSignFlippedAll',
                    'HRFmeanForInGroupVoxelTrial','HRFstdForInGroupVoxelTrial','HRFtvalForInGroupTrial']
    saveVarDict = {saveVarStr:globals()[saveVarStr] for saveVarStr in saveVarStrList}

    # save specified variables as npz format
    saveFileName = savePath + saveTitleBase + '.npz'

    np.savez(saveFileName, **saveVarDict)

# done
