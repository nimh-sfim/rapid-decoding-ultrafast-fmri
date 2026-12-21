# decodeSparse.py --- decoding object categories from a series of fMRI signals (only for superordinate categories) using sparse decoders
#
# This script was originally written by 
# Kenshu Koiso (k.koiso@maastrichtuniversity.nl)
# Yoichi Miyawaki (yoichi.miyawaki@{nih.gov, uec.ac.jp})
#

import pandas as pd
import numpy as np
import scipy.signal as ssignal
import json as js
import sys, os, argparse

from sklearn import model_selection
from sklearn import preprocessing
import nibabel as nib

import matplotlib as mpl
mpl.use('Agg') # suppress the display of figures
import matplotlib.pyplot as plt

# lib directory should be located in ../../libRapidDecode
sys.path.append(os.path.join(os.path.dirname(__file__), '../../'))
from libRapidDecode import bichance
from libRapidDecode import SLR

p = argparse.ArgumentParser()
p.add_argument('-sbjDir', '--sbjDirID', type=str, required=True)
p.add_argument('-sbj', '--sbjID', type=str, required=True)
p.add_argument('-nw', '--nVolWindow', type=int, required=False, default=3)
p.add_argument('-ot', '--outlierThrs', type=int, required=False, default=1)
p.add_argument('-sts', '--statThrsPstr', type=str, required=False, default=0.001)
p.add_argument('-nv', '--nVoxel', type=str, required=False, default=400) # positive number: top # voxel, negative number: bottom # voxel, all: no selection
p.add_argument('-roi', '--roiStr', type=str, required=False, default='HVC')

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

    # loading dataset and parameters
    expPath = '../../'
    maskSubDir = 'mask_intact_vs_scramble_tstat_onesided_p%s_clusterNN1vx40_GlasserMasked/' % statThrsPstr
    resultDir = 'sparse/results_sparse/%s/result.thrs%dp/' % (sbjDirID, outlierThrs)
    dataPath = os.path.join(expPath, 'preprocessed', sbjDirID, 'dataset', maskSubDir)
    preprocessedGridPath = 'sparse/preprocessed_grid'

    # anat mask option
    anatMaskOption = '_indvGM'

    savePath = os.path.join(expPath, resultDir, maskSubDir,
                        'decode%s/%s/voxel.top%s/super.runmeanNorm/' 
                        % (anatMaskOption, roiStr, nVoxel))

    datasetFileName = os.path.join(dataPath, '%s_func_anat%s_dataset.hdf5' % (sbjID, anatMaskOption))
    paramFileName = os.path.join(dataPath, '%s_func_anat%s_dataset.json' % (sbjID, anatMaskOption))
    
    # set target label
    targetLabelList = ['trMammal','trVehicle'] # these labels cover the stimulus and ISI periods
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

    # set method for outlier removal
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
    print('===== Shift fmri volumes as specified to compensate for HRF delay =====')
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
        print('other outlier removal methods have not been implemented')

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

    # run-wise normalization using run mean
    print('===== Run-wise PSC normalization =====')
    for runIdx in runList:
        tmp = fmri.loc[pd.IndexSlice[runIdx,:],:]
        m = tmp.mean(axis=0)
        tmp = (tmp - m) / m
        fmri.loc[tmp.index, tmp.columns] = tmp

    #
    # decoding loop
    #

    # drop prerest period (supposed to be labeled with 0)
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
    clf = SLR(verbose=True)
    cv = model_selection.LeaveOneGroupOut()

    # use run-wise PSC normalized signals for decoding
    fmri1 = fmri

    # get number of features
    nFeature = fmri1.shape[1]

    # result store matrix initialization
    cvTrainPredMat = np.zeros(((nRun-1) * nTrial * nRun, 0))
    cvTrainLabelMat = np.zeros(((nRun-1) * nTrial * nRun, 0))
    cvTrainProbMat = np.zeros(((nRun-1) * nTrial * nRun, 2, 0))
    cvTrainScoreMat = np.zeros((nRun, 0))
    cvTrainCoefMat = np.zeros((nRun, nFeature, 0))
    cvTrainInterceptMat = np.zeros((nRun, 0))

    cvTestPredMat = np.zeros((nRun * nTrial, 0))
    cvTestLabelMat = np.zeros((nRun * nTrial, 0))
    cvTestProbMat = np.zeros((nRun * nTrial, 2, 0))
    cvTestScoreMat = np.zeros((nRun, 0))

    # initialize arrays for voxel selection maps
    allvoxels0 = np.zeros((64,64,9,0))
    allvoxels1 = np.zeros((64,64,9,0))
    allvoxels2 = np.zeros((64,64,9,0))
    allvoxels3 = np.zeros((64,64,9,0))
    allvoxels4 = np.zeros((64,64,9,0))
    allvoxels5 = np.zeros((64,64,9,0))
    allvoxels6 = np.zeros((64,64,9,0))
    allvoxels7 = np.zeros((64,64,9,0))
    allvoxels8 = np.zeros((64,64,9,0))
    allvoxels9 = np.zeros((64,64,9,0))

    # extract min trial length
    trialVolDiffSet = np.diff(np.array(fmri1.index.get_level_values(trialVolLevel)))
    minTrialLength = np.nanmin(np.abs(trialVolDiffSet[(trialVolDiffSet!=1)&(trialVolDiffSet!=-(prerestVolLength-1))])) + 1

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

        # report how many voxels in ROI
        vovel400label = np.concatenate((fmri2.Obj_LH.columns.array,fmri2.Obj_RH.columns.array),axis=0)
        print('number of voxels in ROI: %d' % len(vovel400label))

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

        # cross-validation loop
        cvTrainPred = np.array([])
        cvTrainLabel = np.array([])
        cvTrainProb = np.array([[],[]]).T
        cvTrainScore = np.array([])
        cvTrainCoef = np.zeros((0,nFeature))
        cvTrainIntercept = np.array([])

        cvTestPred = np.array([])
        cvTestLabel = np.array([])
        cvTestProb = np.array([[],[]]).T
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

            ytrain2 = labelEncoder.fit_transform(ytrain)
            clf.fit(Xtrain, ytrain2) 

            cvTrainPred = np.r_[cvTrainPred,  clf.predict(Xtrain)]
            cvTrainLabel = np.r_[cvTrainLabel, ytrain]
            cvTrainProb = np.r_[cvTrainProb,  clf.predict_proba(Xtrain)]
            cvTrainScore = np.r_[cvTrainScore, clf.score(Xtrain, ytrain2)]
            cvTrainCoef = np.r_[cvTrainCoef, (clf.coef_).T] 
            cvTrainIntercept = np.r_[cvTrainIntercept, clf.intercept_]

            ytest2 = labelEncoder.fit_transform(ytest)
            cvTestPred = np.r_[cvTestPred,  clf.predict(Xtest)]
            cvTestLabel = np.r_[cvTestLabel, ytest]
            cvTestProb = np.r_[cvTestProb,  clf.predict_proba(Xtest)]
            cvTestScore = np.r_[cvTestScore, clf.score(Xtest, ytest2)]


        # append results
        cvTrainPredMat = np.concatenate((cvTrainPredMat, cvTrainPred[:,np.newaxis]), axis=1)
        cvTrainLabelMat = np.concatenate((cvTrainLabelMat, cvTrainLabel[:,np.newaxis]), axis=1)
        cvTrainProbMat = np.concatenate((cvTrainProbMat, cvTrainProb[:,:,np.newaxis]), axis=2)
        cvTrainScoreMat = np.concatenate((cvTrainScoreMat, cvTrainScore[:,np.newaxis]), axis=1)
        cvTrainCoefMat = np.concatenate((cvTrainCoefMat, cvTrainCoef[:,:,np.newaxis]), axis=2)
        cvTrainInterceptMat = np.concatenate((cvTrainInterceptMat, cvTrainIntercept[:,np.newaxis]), axis=1)

        cvTestPredMat = np.concatenate((cvTestPredMat, cvTestPred[:,np.newaxis]), axis=1)
        cvTestLabelMat = np.concatenate((cvTestLabelMat, cvTestLabel[:,np.newaxis]), axis=1)
        cvTestProbMat = np.concatenate((cvTestProbMat, cvTestProb[:,:,np.newaxis]), axis=2)
        cvTestScoreMat = np.concatenate((cvTestScoreMat, cvTestScore[:,np.newaxis]), axis=1)

        ## identify voxels selected by SLR
        vovel400label = np.concatenate((fmri2.Obj_LH.columns.array,fmri2.Obj_RH.columns.array),axis=0)
        for cvIdx, (trainIdx, testIdx) in enumerate(cv.split(X, y, cvGroup)):
            chosenvoxel = np.nonzero(cvTrainCoef[cvIdx]) 
            a = vovel400label[chosenvoxel[0]]
            a = a.astype('int64')
            voxels = np.zeros(64*64*9)
            voxels[a] = 1
            voxels = voxels.reshape([64,64,9],order='F')
            if cvIdx == 0:
                allvoxels0 = np.concatenate((allvoxels0, voxels[:,:,:,np.newaxis]),axis=3)
            elif cvIdx == 1:
                allvoxels1 = np.concatenate((allvoxels1, voxels[:,:,:,np.newaxis]),axis=3)
            elif cvIdx == 2:
                allvoxels2 = np.concatenate((allvoxels2, voxels[:,:,:,np.newaxis]),axis=3)
            elif cvIdx == 3:
                allvoxels3 = np.concatenate((allvoxels3, voxels[:,:,:,np.newaxis]),axis=3)
            elif cvIdx == 4:
                allvoxels4 = np.concatenate((allvoxels4, voxels[:,:,:,np.newaxis]),axis=3)
            elif cvIdx == 5:
                allvoxels5 = np.concatenate((allvoxels5, voxels[:,:,:,np.newaxis]),axis=3)
            elif cvIdx == 6:
                allvoxels6 = np.concatenate((allvoxels6, voxels[:,:,:,np.newaxis]),axis=3)
            elif cvIdx == 7:
                allvoxels7 = np.concatenate((allvoxels7, voxels[:,:,:,np.newaxis]),axis=3)
            elif cvIdx == 8:
                allvoxels8 = np.concatenate((allvoxels8, voxels[:,:,:,np.newaxis]),axis=3)
            elif cvIdx == 9:
                allvoxels9 = np.concatenate((allvoxels9, voxels[:,:,:,np.newaxis]),axis=3)


    if not os.path.exists(savePath):
        os.makedirs(savePath)

    # save voxel selection maps as NIfTI files
    niipath = os.path.join(expPath, preprocessedGridPath, sbjID, f'pb03.{sbjID}_flocIntScr.r01.volreg.nii.gz')
    nii0 = nib.load(niipath)
    for cvIdx, (trainIdx, testIdx) in enumerate(cv.split(X, y, cvGroup)):
        resultTitle = "%s_chosenvoxel_SLR_%s" % (sbjID,cvIdx)
        saveDataFormat = 'nii.gz'
        saveDataFileName = savePath + resultTitle + '.' + saveDataFormat
        if cvIdx == 0:
            nii1 = nib.Nifti1Image(allvoxels0,affine=nii0.affine)
            nib.save(nii1,saveDataFileName)
        elif cvIdx == 1:
            nii1 = nib.Nifti1Image(allvoxels1,affine=nii0.affine)
            nib.save(nii1,saveDataFileName)
        elif cvIdx == 2:
            nii1 = nib.Nifti1Image(allvoxels2,affine=nii0.affine)
            nib.save(nii1,saveDataFileName)
        elif cvIdx == 3:
            nii1 = nib.Nifti1Image(allvoxels3,affine=nii0.affine)
            nib.save(nii1,saveDataFileName)
        elif cvIdx == 4:
            nii1 = nib.Nifti1Image(allvoxels4,affine=nii0.affine)
            nib.save(nii1,saveDataFileName)
        elif cvIdx == 5:
            nii1 = nib.Nifti1Image(allvoxels5,affine=nii0.affine)
            nib.save(nii1,saveDataFileName)
        elif cvIdx == 6:
            nii1 = nib.Nifti1Image(allvoxels6,affine=nii0.affine)
            nib.save(nii1,saveDataFileName)
        elif cvIdx == 7:
            nii1 = nib.Nifti1Image(allvoxels7,affine=nii0.affine)
            nib.save(nii1,saveDataFileName)
        elif cvIdx == 8:
            nii1 = nib.Nifti1Image(allvoxels8,affine=nii0.affine)
            nib.save(nii1,saveDataFileName)
        elif cvIdx == 9:
            nii1 = nib.Nifti1Image(allvoxels9,affine=nii0.affine)
            nib.save(nii1,saveDataFileName)

    # result summary
    resultTitle = "%s_%s_nVolWin%s%s_winAvr%s" % (sbjID, '_vs_'.join(targetLabelList), nVolWindow, timeWindowDirection, timeWindowMode)

    # save variable list
    saveVarStrList = ['tList', 'volStartList','cvTrainPredMat', 'cvTrainLabelMat', 'cvTrainProbMat', 'cvTrainScoreMat',
                'cvTestPredMat', 'cvTestLabelMat', 'cvTestScoreMat', 'cvTestProbMat','cvTrainCoefMat','cvTrainInterceptMat']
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
