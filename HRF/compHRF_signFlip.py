# compHRF_signFlip.py ---  compute a hemodynamic response function from a series of fMRI signals (only for superordinate categories) and sign-flip permutation HRF for null distribution
#
# This script is originally written by Yoichi Miyawaki (yoichi.miyawaki@uec.ac.jp)
#

import pandas as pd
import numpy as np
import scipy.signal as ssignal
import json as js
import sys, os, re, argparse

import matplotlib.pyplot as plt

p = argparse.ArgumentParser()
p.add_argument('-sbj', '--sbjID', type=str, required=True)
p.add_argument('-sbjDir', '--sbjDirID', type=str, required=True)
p.add_argument('-nw', '--nVolWindow', type=int, required=False, default=3)
p.add_argument('-ot', '--outlierThrs', type=int, required=False, default=1)
p.add_argument('-sts', '--statThrsPstr', type=str, required=False, default=0.001)
p.add_argument('-nv', '--nVoxel', type=str, required=False, default=400)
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
    nVoxel = args.nVoxel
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
                            'compHRF%s/%s/voxel.top%s/super.postTrialNorm.stdTrial.shuffle/'
                            % (anatMaskOption, roiStr, nVoxel))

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
    if nVoxel == 'all':
        selectVoxNumStat = np.Inf
    else:
        selectVoxNumStat = int(nVoxel)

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

    # decoding result path
    decResPath = os.path.join(expPath, resultDir, maskSubDir, \
        'decode%s/%s/voxel.top%s/super.postTrialNorm/' % (anatMaskOption, roiStr, nVoxel))
    decResFileName = os.path.join(decResPath, '%s_%s_nVolWin%s%s_winAvr%s.npz' % (
        sbjID, '_vs_'.join(targetLabelList), nVolWindow, timeWindowDirection, timeWindowMode))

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

    # loading decoding result
    with np.load(decResFileName) as decRes:
        decTime = decRes['tList']
        decTestPred = decRes['cvTestPredMat']
        decScoreMat = decRes['cvTestScoreMat']
        decWeightMat = decRes['cvTrainCoefMat']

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
        print('%d voxels were removed as outliers across all runs' % sum(maskIdx))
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

    # check voxel uniqueness (level=1)
    voxel_ids = fmri.columns.get_level_values(voxLevel)
    if not pd.Index(voxel_ids).is_unique:
        sys.exit('Error: voxelID is not unique (level=1)')
    else:
        print('OK: voxelID is unique (level=1)')

    # trial level normalization using baselinePeriod
    # use the first second after stimulus onset as the baseline to calculate trial-wise percent signal change
    fmri1 = pd.DataFrame(data=None, index=None, columns=None, dtype=None, copy=False)
    for gName, gX in fmri.groupby(level=['run','trial']):
        gXmat = np.array(gX)
        m = gXmat[baselinePeriod,:].mean(axis=0)
        trialPSC = (gXmat-m)/m
        gXn = pd.DataFrame(trialPSC, index=gX.index, columns=gX.columns) # convert to trial-wise PSC

        fmri1 = pd.concat([fmri1, gXn],axis=0)

    # extract subject ID number from sbjID string to use it for random seed generation
    sbjIdxNum = int(re.search(r'S(\d+)', sbjID).group(1))
    print(f'\nExtracted subject index number: {sbjIdxNum} from sbjID: {sbjID}\n')

    for targetIdx, targetLabel in enumerate(targetLabelList):

        # extract min trial length
        trialVolDiffSet = np.diff(np.array(fmri1.index.get_level_values(trialVolLevel)))
        minTrialLength = np.nanmin(np.abs(trialVolDiffSet[(trialVolDiffSet!=1)&(trialVolDiffSet!=-(prerestVolLength-1))])) + 1
        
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

        # trial extraction for the same target label
        X = fmri2.loc[np.any(label2[targetLabel]>0, axis=1),:]
        y = label2.loc[np.any(label2[targetLabel]>0, axis=1),:]

        # convert into numpy array
        X = np.array(X)
        y = np.array(y)
        sv = np.array(stat)

        X = X.reshape([int(X.shape[0]/minTrialLength), int(minTrialLength), X.shape[1]])
        y = y.reshape([int(y.shape[0]/minTrialLength), int(minTrialLength), y.shape[1]])

        # get sort index by stat value (descending)
        svSortIdx = np.argsort(sv, kind='mergesort')[::-1]

        # sort voxel order based on stat values
        XSorted = X[:,:,svSortIdx]
        # NOTE: This stat-based sorting is retained for consistency
        # with compHRF.py and reproducibility of the original analysis.
        
        # change axis
        XSorted = XSorted.transpose(1,2,0)

        # apply smoothing
        nSmoothWin = nVolWindow*2+1
        smoothWin = np.ones(nSmoothWin)/nSmoothWin
        XSortedSmoothed = np.zeros((XSorted.shape[0]-nSmoothWin+1, XSorted.shape[1], XSorted.shape[2]))

        for trialIdx in range(0,XSorted.shape[2]):
            for voxelIdx in range(0,XSorted.shape[1]):
                XSortedSmoothed[:,voxelIdx,trialIdx] = np.convolve(XSorted[:,voxelIdx,trialIdx], smoothWin, mode='valid')
        
        # compensate smoothing window in time
        if nVolWindow > 0:
            tList_preSmooth = tList
            tList = tList[nVolWindow:-nVolWindow]
        else:
            tList_preSmooth = tList
        
        if len(tList) != len(decTime):
            raise ValueError("Length mismatch between tList and decTime")
        if not (tList == decTime).all():
            raise ValueError("Time vectors differ")
        print("Time vectors match and have length %d" % len(tList))
        
        # trial average and voxel average
        XSortedSmoothedTrialMean = np.mean(XSortedSmoothed, axis=2) # average across trials
        XSortedSmoothedVoxelMean = np.mean(XSortedSmoothed, axis=1) # average across voxels
        
        #
        # sign flipping permutation for generating null distribution of mean HRF across trials
        #
        nTime, nTrial = XSortedSmoothedVoxelMean.shape

        for shuffleSeed in range(shuffleSeedStart, shuffleSeedEnd):

            # random seed for reproducibility
            thisSeed = shuffleSeed + 10000*targetIdx + 100000*sbjIdxNum # to make sure different seed for different target label and subject
            rng = np.random.RandomState(thisSeed)

            # generate sign flip pattern
            signFlipPattern = rng.choice([-1, 1], size=(nTrial,1))

            # apply sign flip to the data
            XSortedSmoothedVoxelMeanSignFlipped = XSortedSmoothedVoxelMean * signFlipPattern.T
    
            # compute mean across trials for the shuffled data
            HRFmeanForVoxelTrialSignFlipped = np.mean(XSortedSmoothedVoxelMeanSignFlipped, axis=1)
            HRFstdForVoxelTrialSignFlipped = np.std(XSortedSmoothedVoxelMeanSignFlipped, axis=1, ddof=1)
            HRFtvalForTrialSignFlipped = HRFmeanForVoxelTrialSignFlipped / (HRFstdForVoxelTrialSignFlipped / np.sqrt(nTrial))

            # store the sign-flipped mean and std HRF as 2D array (time x shuffle) for later comparison
            if shuffleSeed == shuffleSeedStart:
                signFlipPatternAll = signFlipPattern # store the sign flip pattern for each shuffle
                HRFmeanForVoxelTrialSignFlippedAll = HRFmeanForVoxelTrialSignFlipped[:, None] # add shuffle dimension
                HRFstdForVoxelTrialSignFlippedAll = HRFstdForVoxelTrialSignFlipped[:, None] # add shuffle dimension
                HRFtvalForTrialSignFlippedAll = HRFtvalForTrialSignFlipped[:, None] # add shuffle dimension

                usedSeedAll = np.array([thisSeed], dtype=np.int64)
            else:
                signFlipPatternAll = np.concatenate((signFlipPatternAll, signFlipPattern), axis=1)
                HRFmeanForVoxelTrialSignFlippedAll = np.concatenate((HRFmeanForVoxelTrialSignFlippedAll, HRFmeanForVoxelTrialSignFlipped[:, None]), axis=1)
                HRFstdForVoxelTrialSignFlippedAll = np.concatenate((HRFstdForVoxelTrialSignFlippedAll, HRFstdForVoxelTrialSignFlipped[:, None]), axis=1)
                HRFtvalForTrialSignFlippedAll = np.concatenate((HRFtvalForTrialSignFlippedAll, HRFtvalForTrialSignFlipped[:, None]), axis=1)

                usedSeedAll = np.concatenate((usedSeedAll, np.array([thisSeed], dtype=np.int64)), axis=0)

        # non-sign-flipped mean HRF across trials for comparison
        HRFmeanForVoxelTrial = XSortedSmoothedVoxelMean.mean(axis=1)
        HRFstdForVoxelTrial = XSortedSmoothedVoxelMean.std(axis=1, ddof=1)
        HRFtvalForTrial = HRFmeanForVoxelTrial / (HRFstdForVoxelTrial / np.sqrt(nTrial))

        #
        # plotting result comparison
        #
        fig0, ax0 = plt.subplots()

        hrf_baseline = 0

        ax0.plot(tList, HRFmeanForVoxelTrialSignFlippedAll,linewidth=0.5)
        ax0.plot(tList, HRFmeanForVoxelTrial,'r-',linewidth=1.5)

        ax0.set_xlabel("Time [s]")
        ax0.set_ylabel("HRF average over voxel then trial (original and sign-flipped)")
        
        ax0.hlines(hrf_baseline, -1, 8,linestyle='-.', color='k', linewidth=1)

        # result summary
        resultTitle = "%s_%s_nVolWin%s%s_winAvr%s_compHRF_%s_signFlip" % (sbjID, '_vs_'.join(targetLabelList), nVolWindow, timeWindowDirection, timeWindowMode, targetLabel)
        plt.title(resultTitle,fontsize=8)

        # summary plot
        saveFigFormat = 'pdf'
        saveFigFileName = savePath + resultTitle + '.' + saveFigFormat
        plt.savefig(saveFigFileName,format=saveFigFormat)
        plt.close()

        fig1, ax1 = plt.subplots()

        t_baseline = 0

        ax1.plot(tList, HRFtvalForTrialSignFlippedAll,linewidth=0.5)
        ax1.plot(tList, HRFtvalForTrial,'r-',linewidth=1.5)

        ax1.set_xlabel("Time [s]")
        ax1.set_ylabel("HRF t-values for trials (original and sign-flipped)")
        
        ax1.hlines(t_baseline, -1, 8,linestyle='-.', color='k', linewidth=1)

        # result summary
        resultTitle = "%s_%s_nVolWin%s%s_winAvr%s_tval_%s_signFlip" % (sbjID, '_vs_'.join(targetLabelList), nVolWindow, timeWindowDirection, timeWindowMode, targetLabel)
        plt.title(resultTitle,fontsize=8)

        # summary plot
        saveFigFormat = 'pdf'
        saveFigFileName = savePath + resultTitle + '.' + saveFigFormat
        plt.savefig(saveFigFileName,format=saveFigFormat)
        plt.close()

        #
        # save variables
        #

        saveTitleBase = "%s_%s_nVolWin%s%s_winAvr%s_compHRF_%s_signFlip" % (sbjID, '_vs_'.join(targetLabelList), nVolWindow, timeWindowDirection, timeWindowMode, targetLabel)

        # save variable list
        saveVarStrList = ['tList', 'tList_preSmooth','nTrial',
                          'XSorted','XSortedSmoothed',
                          'XSortedSmoothedTrialMean', 'XSortedSmoothedVoxelMean',
                          'signFlipPatternAll', 'usedSeedAll',
                          'HRFmeanForVoxelTrialSignFlippedAll', 'HRFstdForVoxelTrialSignFlippedAll','HRFtvalForTrialSignFlippedAll',
                          'HRFmeanForVoxelTrial','HRFstdForVoxelTrial','HRFtvalForTrial']
        saveVarDict = {saveVarStr:globals()[saveVarStr] for saveVarStr in saveVarStrList}

        # save specified variables as npz format
        saveFileName = savePath + saveTitleBase + '.npz'

        np.savez(saveFileName, **saveVarDict)

# done