# decodeSplitHalf.py --- decoding object categories from a series of fMRI signals (only for superordinate categories) using a half of the data
#
# This script is originally written by Yoichi Miyawaki (yoichi.miyawaki@{nih.gov, uec.ac.jp})
#

import pandas as pd
import numpy as np
import scipy.signal as ssignal
import json as js
import sys, os, argparse

from sklearn import model_selection
from sklearn import preprocessing
from sklearn import svm

import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt

# lib directory should be located in ../libRapidDecode
sys.path.append(os.path.join(os.path.dirname(__file__), '../'))
from libRapidDecode import bichance

p = argparse.ArgumentParser()
p.add_argument('-sbjDir', '--sbjDirID', type=str, required=True)
p.add_argument('-sbj', '--sbjID', type=str, required=True)
p.add_argument('-nw', '--nVolWindow', type=int, required=False, default=3)
p.add_argument('-ot', '--outlierThrs', type=int, required=False, default=1)
p.add_argument('-sts', '--statThrsPstr', type=str, required=False, default=0.001)
p.add_argument('-nv', '--nVoxel', type=str, required=False, default=400) # positive number: top # voxel, negative number: bottom # voxel, all: no selection
p.add_argument('-roi', '--roiStr', type=str, required=False, default='HVC')
p.add_argument('-rp','--runParity', type=str, required=False, default='odd',
               choices=['odd', 'even'],
               help='Use only odd or even runs for CV')

# label shuffling options (added 20260207 by YM for revision)
p.add_argument('-shfl', '--shuffleLabel', type=int, required=False, default=0)
p.add_argument('-shfl_s', '--shuffleSeed', type=int, required=False, default=0)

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
    runParity = args.runParity

    # label shuffling options (added 20260207 by YM for revision)
    shuffleLabel = args.shuffleLabel
    shuffleSeed = args.shuffleSeed

    print('===== Run split-half analysis (%s run) =====' % runParity)

    # roi list definition
    if roiStr == 'HVC':
        roiList = ['Obj_LH', 'Obj_RH']
    else:
        sys.stderr.write('undefined ROI name (for now)')
        sys.exit(1)

    # loading dataset and parameters
    expPath = '../'
    maskSubDir = 'mask_intact_vs_scramble_tstat_onesided_p%s_clusterNN1vx40_GlasserMasked/' % statThrsPstr
    resultDir = 'results/%s/result.thrs%dp/' % (sbjDirID, outlierThrs)
    dataPath = os.path.join(expPath, 'preprocessed', sbjDirID, 'dataset', maskSubDir)

    anatMaskOption = '_indvGM'

    savePath = os.path.join(expPath, resultDir, maskSubDir, 
                            'decode%s/%s/voxel.top%s/super.postTrialNorm.%sRun/' 
                            % (anatMaskOption, roiStr, nVoxel, runParity))

    datasetFileName = os.path.join(dataPath, 
                                   '%s_func_anat%s_dataset.hdf5' 
                                   % (sbjID, anatMaskOption))
    paramFileName = os.path.join(dataPath, 
                                 '%s_func_anat%s_dataset.json' 
                                 % (sbjID, anatMaskOption))

    # label shuffling options (added 20260207 by YM for revision)
    if shuffleLabel == 1:
        tmpPath = os.path.normpath(savePath)    # normalize '/' at the end
        parent = os.path.dirname(tmpPath)       # parent directory
        base = os.path.basename(tmpPath)        # the last directory name
        savePath = os.path.join(parent, base + '.shuffle/') # add '.shuffle'

    # set taget label
    targetLabelList = ['trMammal','trVehicle'] # this label filled up stim + isi period
    targetLabelEncoding = [1, 2]
    targetLabelLevel = 0

    # set ROI axis and level 
    roiAxis = 1
    roiLevel = 0

    # set voxel level
    voxLevel = 1

    # select voxel statistics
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

    print('loading %s\n' % datasetFileName)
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

    nTrial = int(fmriOrg.index.get_level_values(trialLevel).max())
    nRun = len(np.unique(fmriOrg.index.get_level_values(runLevel)))
    
    if len(np.setdiff1d(fmriOrg.index.get_level_values(trialLevel), 0)) != nTrial:
        print('****** WARNING: number of trials do not match to total number of unique trial ID ******')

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
    print('===== Shift fmri volumus as specifed to compansate HRF delay =====')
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

        # report the number of voxels removed as outliers
        print('%d voxels were removed as outliers' % sum(maskIdx))

    else:
        print('other ourtlier method has not been implemented')
    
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
    # decoding loop
    #
    
    # drop prerest period (supposed to be labeld with 0) 
    fmri = fmri.drop(index=0,level=trialLevel)
    label = label.drop(index=0,level=trialLevel)

    # check voxel uniqueness (level=1)
    voxel_ids = fmri.columns.get_level_values(voxLevel)
    if not pd.Index(voxel_ids).is_unique:
        sys.exit('Error: voxelID is not unique (level=1)')
    else:
        print('OK: voxelID is unique (level=1)')

    # preparing classification
    scaler = preprocessing.StandardScaler()
    labelEncoder = preprocessing.LabelEncoder()
    clf = svm.SVC(kernel='linear', random_state=0) # ommitted probability estimation for accelarating the code
    cv = model_selection.LeaveOneGroupOut()

    # baseline period to convert signal into percent signal change
    baselinePeriodSec = 1 # in second
    baselinePeriodPoint = int(baselinePeriodSec/TR) # in second / TR = points
    baselinePeriod = np.arange(0,baselinePeriodPoint)

    # trial level normalization using baselinePeriod
    # use the first second of each trial as the baseline for percent signal change
    fmri1 = pd.DataFrame(data=None, index=None, columns=None, dtype=None, copy=False)
    for gName, gX in fmri.groupby(level=['run','trial']):
        gXmat = np.array(gX)
        m = gXmat[baselinePeriod,:].mean(axis=0)
        trialPSC = (gXmat-m)/m
        gXn = pd.DataFrame(trialPSC, index=gX.index, columns=gX.columns) # conver to trial-wise PSC

        fmri1 = pd.concat([fmri1, gXn],axis=0) 

    # get number of feature
    nFeature = fmri1.shape[1]

    # extract min trial length (moved before split-half masking to avoid potential bias in trial length estimation due to split-half masking)
    # minTrialLength should be extracted from all runs otherwise half splitting may cause difference in trial length estimation
    # 2026/03/01 by YM
    trialVolDiffSet = np.diff(np.array(fmri1.index.get_level_values(trialVolLevel)))
    minTrialLength = np.nanmin(np.abs(trialVolDiffSet[(trialVolDiffSet!=1)&(trialVolDiffSet!=-(prerestVolLength-1))])) + 1
    
    #
    # === split-half (run-wise) ===
    #

    print('===== Split-half: keep only %s runs =====' % runParity)
    runVals = fmri1.index.get_level_values(runLevel)
    if runParity == 'odd':
        runMask = (runVals % 2) == 0 # to recognize 0-based run index as 1-based run label, odd runs will have even values in 0-based indexing
    elif runParity == 'even':
        runMask = (runVals % 2) == 1 # to recognize 0-based run index as 1-based run label, even runs will have odd values in 0-based indexing
    else:
        sys.exit('Error: runParity must be odd or even')

    fmri1 = fmri1.loc[runMask]
    label = label.loc[runMask]

    # safety check: fmri and label must have identical indices
    if not fmri1.index.equals(label.index):
        sys.exit('Error: fmri and label indices are not aligned after split-half masking')

    # set scan time range
    if timeWindowDirection == 'both':
        volStartList = np.arange(0, minTrialLength - 2*nVolWindow, volStep)
        tList = volStartList + nVolWindow
    elif timeWindowDirection == 'forward':
        volStartList = np.arange(0, minTrialLength - nVolWindow, volStep)
        tList = volStartList
    elif timeWindowDirection == 'backward':
        volStartList = np.arange(0, minTrialLength - nVolWindow, volStep)
        tList = volStartList + nVolWindow
    else:
        sys.exit('Error: wrong timeWindowDirection')

    # convert tList into physical time
    tList = tList * TR

    for volIdx, volStart in enumerate(volStartList):

        if timeWindowDirection == 'both':
            volEnd = volStart + 2*nVolWindow + 1
        elif timeWindowDirection == 'forward' or timeWindowDirection == 'backward':
            volEnd = volStart + nVolWindow + 1
        
        print("vol idx = %d, vol = %d" % (volIdx, volStart))

        # extract data and label chunk with the same timing from the beginning of the trial
        fmri2 = fmri1.loc[pd.IndexSlice[:,:,:,np.arange(volStart, volEnd)],:] 
        label2 = label.loc[pd.IndexSlice[:,:,:,np.arange(volStart, volEnd)],:]

        # block averaging
        if timeWindowMode == 'tAvr':
            X = fmri2.groupby(level=['run','trial']).mean()
            y = label2[targetLabelList].groupby(level=['run','trial']).mean()
        elif timeWindowMode == 'stFeat':
            X = pd.DataFrame(data=None, index=None, columns=None, dtype=None, copy=False)

            for gName, gX in fmri2.groupby(level=['run','trial']):
                X = pd.concat([X, gX.droplevel('vol').unstack('trialVol').sort_index(axis=1,level='trialVol')], axis=0)

            y = label2[targetLabelList].groupby(level=['run','trial']).mean()

        elif timeWindowMode == 'tOrg':
            X = fmri2
            y = label2[targetLabelList]
        else:
            sys.exit('unknown time window mode')

        # relabeling
        y = y.groupby(axis=1, level=targetLabelLevel).sum()
        if ((y > 1).any(axis=0).any()) | ((y.sum(axis=1) != 1).any()):
            sys.exit('label overlaps were found')

        y = (y * targetLabelEncoding).sum(axis=1)

        # get cross-validation group split
        cvGroup = y.index.get_level_values(runLevel)

        # convert into numpy array
        X = np.array(X)
        y = np.array(y)

        # label shuffle code block 20260207 by YM
        if shuffleLabel == 1:
            rng = np.random.RandomState(shuffleSeed) # this is for a new version to preserve temporal correlation (20261128)
            y_shuf = y.copy()
            cvGroup_np = np.array(cvGroup)

            for g in np.unique(cvGroup_np):
                idx = np.where(cvGroup_np == g)[0]
                perm = rng.permutation(len(idx))
                y_shuf[idx] = y_shuf[idx][perm]

            y = y_shuf

        # cross-validation loop
        cvTrainPred = np.array([])
        cvTrainLabel = np.array([])
        cvTrainScore = np.array([])
        cvTrainCoef = np.zeros((0,nFeature))
        cvTrainIntercept = np.array([])

        cvTestPred = np.array([])
        cvTestLabel = np.array([])
        cvTestScore = np.array([])
          
        for cvIdx, (trainIdx, testIdx) in enumerate(cv.split(X, y, cvGroup)):
            print("cv %d" % cvIdx)
            Xtrain, Xtest = X[trainIdx], X[testIdx]
            ytrain, ytest = y[trainIdx], y[testIdx]
            
            # check label balance in training dataset
            uLabel, uLabelCount = np.unique(ytrain, return_counts=True)
            if len(np.unique(uLabelCount)) != 1:
                print('***** WARNING: number of labels for each class is not balanced *****')
            else:
                print('label balance check passed')

            # signal scaling (preprocessed feature levels)
            scaler.fit(Xtrain)
            Xtrain = scaler.transform(Xtrain)
            Xtest = scaler.transform(Xtest)

            clf.fit(Xtrain, ytrain)

            cvTrainPred = np.r_[cvTrainPred,  clf.predict(Xtrain)]
            cvTrainLabel = np.r_[cvTrainLabel, ytrain] 
            cvTrainScore = np.r_[cvTrainScore, clf.score(Xtrain, ytrain)] 
            cvTrainCoef = np.r_[cvTrainCoef, clf.coef_]
            cvTrainIntercept = np.r_[cvTrainIntercept, clf.intercept_]

            cvTestPred = np.r_[cvTestPred,  clf.predict(Xtest)]
            cvTestLabel = np.r_[cvTestLabel, ytest] 
            cvTestScore = np.r_[cvTestScore, clf.score(Xtest, ytest)] 

        if volIdx == 0:
            cvTrainPredMat = cvTrainPred[:,np.newaxis]
            cvTrainLabelMat = cvTrainLabel[:,np.newaxis]
            cvTrainScoreMat = cvTrainScore[:,np.newaxis]
            cvTrainCoefMat = cvTrainCoef[:,:,np.newaxis]
            cvTrainInterceptMat = cvTrainIntercept[:,np.newaxis]

            cvTestPredMat = cvTestPred[:,np.newaxis]
            cvTestLabelMat = cvTestLabel[:,np.newaxis]
            cvTestScoreMat = cvTestScore[:,np.newaxis]
        else:
            # variables to store all results
            cvTrainPredMat = np.concatenate((cvTrainPredMat, cvTrainPred[:,np.newaxis]), axis=1) 
            cvTrainLabelMat = np.concatenate((cvTrainLabelMat, cvTrainLabel[:,np.newaxis]), axis=1)
            cvTrainScoreMat = np.concatenate((cvTrainScoreMat, cvTrainScore[:,np.newaxis]), axis=1)
            cvTrainCoefMat = np.concatenate((cvTrainCoefMat, cvTrainCoef[:,:,np.newaxis]), axis=2)
            cvTrainInterceptMat = np.concatenate((cvTrainInterceptMat, cvTrainIntercept[:,np.newaxis]), axis=1)

            cvTestPredMat = np.concatenate((cvTestPredMat, cvTestPred[:,np.newaxis]), axis=1) 
            cvTestLabelMat = np.concatenate((cvTestLabelMat, cvTestLabel[:,np.newaxis]), axis=1)
            cvTestScoreMat = np.concatenate((cvTestScoreMat, cvTestScore[:,np.newaxis]), axis=1)

    if not os.path.exists(savePath):
        os.makedirs(savePath)

    # result summary
    if shuffleLabel == 1:
        resultTitle = "%s_%s_nVolWin%s%s_winAvr%s_%sRun_shfl_s%s" % (sbjID, '_vs_'.join(targetLabelList), nVolWindow, timeWindowDirection, timeWindowMode,runParity,shuffleSeed)
    else:
        resultTitle = "%s_%s_nVolWin%s%s_winAvr%s_%sRun" % (sbjID, '_vs_'.join(targetLabelList), nVolWindow, timeWindowDirection, timeWindowMode,runParity)

    saveVarStrList = ['tList', 'volStartList',
                        'cvTrainPredMat', 'cvTrainLabelMat', 'cvTrainScoreMat',
                        'cvTestPredMat', 'cvTestLabelMat', 'cvTestScoreMat',
                        'cvTrainCoefMat','cvTrainInterceptMat']

    saveVarDict = {saveVarStr:globals()[saveVarStr] for saveVarStr in saveVarStrList}

    # save specified variables as npz format
    saveFileName = savePath + resultTitle + '.npz'
    
    np.savez(saveFileName, **saveVarDict)

    # summary plot
    # statistics
    testSampleSize = cvTestPredMat.shape[0]
    chanceRate, nChance = bichance(testSampleSize, statClassProb, statAlpha, statSide)
    t = tList
    acc = np.mean(cvTestScoreMat,axis=0)*100

    tMin = -1
    tMax = 8
    accMin = 40
    accMax = 100

    plt.plot(t, acc, '.-')

    plt.title(resultTitle)

    plt.xlabel('Time [s]')
    plt.ylabel('Decoding accuracy [%correct]')

    plt.xlim(tMin, tMax)
    plt.ylim(accMin, accMax)

    plt.axhline(50, linestyle='-.', color='k', linewidth=1) # asymptotic chance
    plt.axhline(chanceRate*100, linestyle='-.', color='gray', linewidth=1) # statistical chance

    saveFigFormat = 'pdf'
    saveFigFileName = savePath + resultTitle + '.' + saveFigFormat
    plt.savefig(saveFigFileName,format=saveFigFormat)

    print('===== End of analysis of this parameter set =====\n\n')
    # done
