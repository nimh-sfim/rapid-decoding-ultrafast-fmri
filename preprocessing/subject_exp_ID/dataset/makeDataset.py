#
# makeDataset.py --- collecting and storing fmri data and event information (stimulus, response, etc)
#                    in pandas DataFrame format for main analyses
#
# 2019/03/15: originally written by Yoichi Miyawaki (yoichi.miyawaki@uec.ac.jp)
#


import pandas as pd
import numpy as np
import scipy.io as sio
import deepdish as dd
import json as js
import sys, os, re, ipdb

########################################################
# save mode selection
########################################################
saveMode = 'separate' 
# 'separate': parameter files are saved as separate JSON file (default)
# 'dd': data and parameters are saved in a single file using deepdish
# 'pd': data and parameters are saved in a single file using HDFStore. *** CAUTION: this may cause pickling of data ***


########################################################
# parameter setting
########################################################
print('\n====== Setting parameters ======')

# subject ID
sbjID = 'S7'
sbjFlocID = 'S7'
nRun = 10

statThrsP = 0.001 # this should be the same as the threshold used for defining the stat cluster mask
statThrsPstr = str(statThrsP).replace('.','')

# data path
expPath = '../' # set as the directory one level above
maskSubDir = 'mask_intact_vs_scramble_tstat_onesided_p%s_clusterNN1vx40_GlasserMasked/' % statThrsPstr
dataPath = expPath + 'roiMaskDumped/'
anatDataPath = expPath + 'roiMaskDumped/'
statPath = expPath + 'roiMaskDumped/'
stimPath = expPath + 'stimMain/'
savePath = expPath + 'dataset/' + maskSubDir

# how sparsely downsampling the data
downSampleFactor = 1

# make directory to save this dataset
if not os.path.exists(savePath):
    os.makedirs(savePath)

# anat mask option
anatMaskOption = '_indvGM'

if downSampleFactor == 1:
    saveFileOption = '_func_anat%s' % anatMaskOption
elif downSampleFactor > 1:
    saveFileOption = '_func_anat%s_ds%d' % (anatMaskOption, downSampleFactor)
else:
    sys.stderr.write('Improper downsampling factor')
    sys.exit(1)

if saveMode == 'dd':
    saveFileName = savePath + sbjID + saveFileOption + '_dataset_dd.hdf5'
elif saveMode == 'pd':
    saveFileName = savePath + sbjID + saveFileOption + '_dataset_pd.hdf5'
elif saveMode == 'separate':
    saveFileName = savePath + sbjID + saveFileOption + '_dataset.hdf5'
    saveParamFileName = savePath + sbjID + saveFileOption + '_dataset.json'
else:
    sys.stderr.write('Unexpected option was specified for saveMode')
    sys.exit(1)

# file save mode
fileMode = 'w'

# number of runs
runList = list(range(1,nRun+1)) # run 1 to nRun

# number of ROIs and their names
roiList = list(range(1,3)) # mask 0001 - 0002
roiNameList = ['Obj_LH', 'Obj_RH'] # rois defined by functional localizer session

anatRoiList = [1, 1001]
anatRoiNameList = ['V1_LH', 'V1_RH'] # rois defined by anatomical atlas (Glasser's atlas in this case)

# stat info index computed by afni_proc.py and their names
statList = [14]
statNameList = ['intact_vs_scramble_tval']

# definition of name of categorical hierarchy of stimulus (higher to lower)
# we used the label name of "Animal" for "Mammal" as superordinate category in the paper, just to intend to use familiar category name
hStimLabel = [
    'Mammal_Human_Male','Mammal_Human_Female',\
    'Mammal_Dog_SiberianHusky','Mammal_Dog_ToyPoodle',\
    'Vehicle_Airplane_AirLiner','Vehicle_Airplane_Fighter',\
    'Vehicle_Car_Jeep','Vehicle_Car_SportsCar',\
    ]

# add 'tr' for each category name, as a meaning for "trial"
hTrialLabel = ['_'.join(tuple(map(lambda s: 'tr'+s, c.split('_')))) for c in hStimLabel]

# definition of name of rest condition in a hierarchical manner (higher to lower)
restLabel = ['rest_prerest_nan','rest_isi_nan','rest_postrest_nan']

# definition of response label
respLabel = ['TaskOnsetVol', 'TaskOnsetTimeDiff', 'RespOnsetVol', 'RespOnsetTimeDiff', 'PressedButton']

# original number of volumes per run for decoding session
nTotalVolOrg = 3040

# TR in second
TR = 0.125
TRdownsample = TR * downSampleFactor

# number of volume to be discarded from the beginning of each run to avoid instability
# NOTE: this script expects fMRI data was already removed with this number of volumes
nDiscardVol = 64

# number of volumes per run
# NOTE: this number can be calculated after loading fMRI data. But, put the number you expected here.
# The script automatically compare this number and run length, and check if the loaded data is correct.
nTotalVol = nTotalVolOrg - nDiscardVol

# Number of leading columns describing voxel positions in the input file
# These columns correspond to rows after transposing the data matrix.
nVoxPosIdx = 7

# define data file name list
loadDfileList = [['pb03.%s_main.r%02d.volreg.tstat_p%s_onesided_atlasMasked%s_statIdx14_roiMask%d.dat' % (sbjID, runIdx, statThrsPstr, anatMaskOption, roiIdx) 
                for runIdx in runList] for roiIdx in roiList] 
loadDanatfileList = [['pb03.%s_main.r%02d.volreg.MNI_Glasser_HCP%s_roiMask%d.dat' % (sbjID, runIdx, anatMaskOption, anatRoiIdx) 
                for runIdx in runList] for anatRoiIdx in anatRoiList] 

# define stat file name list
loadStatfileList = ['stats.%s_flocIntScr_REML_tstat_p%s_onesided_atlasMasked%s_statIdx14_roi%d.dat' % (sbjFlocID, statThrsPstr, anatMaskOption, roiIdx) for roiIdx in roiList]
loadStatAnatfileList = ['stats.%s_flocIntScr_REML_tstat_atlasMasked%s_statIdx14_anat_roi%d.dat' % (sbjFlocID, anatMaskOption, roiIdx) for roiIdx in anatRoiList] 

# define stimulus file name list
loadSfileList = ['%s_mainInt%03d_task.mat' % (sbjID, runIdx) for runIdx in runList]

# define response file name list
loadRfileList = ['%s_mainInt%03d_task.mat' % (sbjID, runIdx) for runIdx in runList]

# list of parameters to be saved
paramKeys = ['sbjID', 'dataPath', 'stimPath', 'runList',
            'roiList','roiNameList','hStimLabel','restLabel',
            'respLabel','nDiscardVol','TR','TRdownsample','downSampleFactor','nTotalVol','saveFileName','nVoxPosIdx',
            'loadDfileList','loadSfileList','loadRfileList']

# level of indexing for time course
runLevel = 0
volLevel = 1
trialLevel = 2
trialVolLevel = 3

print('done')

########################################################
# loading univariate statistical data
########################################################
print('\n====== Loading, curating, saving statistical data ======')

# statistical ROI stat

# initialize DataFrame for statistical data (stat type x roi)
dfStatall = pd.DataFrame(data=None, index=None, columns=None, dtype=None, copy=False)
for roiIdx in roiList:        
    print('\n=== roi index: %s ===' % roiIdx)        

    # initialize DataFrame for each ROI        
    dfStatroi = pd.DataFrame(data=None, index=None, columns=None, dtype=None, copy=False)
    for statName in statNameList:
        loadFileName = statPath + loadStatfileList[roiIdx-1]
        print('loading %s...' % loadFileName)

        # loading statistical value into DataFrame in pandas format
        dfStat = pd.read_csv(loadFileName, header=None, sep=' ')
        
        dfStat = dfStat.T # transpose to (voxel position info + stat value)  x voxel dimension
        
        voxList = dfStat.loc[0,:] # extract voxel index

        dfStat = dfStat.loc[nVoxPosIdx:, :] # remove rows representing voxel location

        # add statistical test label (row direction)
        if isinstance(statName, str): # fixed 20260525
            dfStat.index = [statName]
        else:
            sys.stderr.write('Unmatched index name is given to dfStat')
            sys.exit(1)

        # add roi and voxel indices as multi-level index (column direction)
        dfStat.columns = pd.MultiIndex.from_arrays(\
                    [[roiNameList[roiIdx-1]] * len(dfStat.columns), 
                    [voxIdx for voxIdx in voxList]], 
                    names=['roi','vox'])

        # concatenate multiple statistical values in row direction
        dfStatroi = pd.concat([dfStatroi, dfStat], axis=0)

        # check unmatched number of voxel index
        if len(dfStatroi.columns) != len(dfStat.columns):
            sys.stderr.write('Unmatched number of voxels are found')
            sys.exit(1)            
    # end of statistical test loop

    # concatenate multiple rois in column
    dfStatall = pd.concat([dfStatall, dfStatroi], axis=1)

# anatomical ROI stat

# initialize DataFrame for statistical data (stat type x roi)
dfStatAnatall = pd.DataFrame(data=None, index=None, columns=None, dtype=None, copy=False)
for anatRoiIdx, roiMaskVal in enumerate(anatRoiList):        
    print('\n=== anat roi index: %s ===' % anatRoiIdx)        

    # initialize DataFrame for each ROI        
    dfStatroi = pd.DataFrame(data=None, index=None, columns=None, dtype=None, copy=False)
    for statName in statNameList:
        loadFileName = statPath + loadStatAnatfileList[anatRoiIdx]
        print('loading %s...' % loadFileName)

        # loading statistical value into DataFrame of pandas format
        dfStat = pd.read_csv(loadFileName, header=None, sep=' ')
        
        dfStat = dfStat.T # transpose to (voxel position info + stat value)  x voxel dimension
        
        voxList = dfStat.loc[0,:] # extract voxel index

        dfStat = dfStat.loc[nVoxPosIdx:, :] # remove rows representing voxel location
        
        # add statistical test label (row direction)
        if isinstance(statName, str): # fixed 20260525
            dfStat.index = [statName]
        else:
            sys.stderr.write('Unmatched index name is given to dfStat')
            sys.exit(1)            

        # add roi and voxel indices as multi-level index (column direction)
        dfStat.columns = pd.MultiIndex.from_arrays(\
                    [[anatRoiNameList[anatRoiIdx]] * len(dfStat.columns), 
                    [voxIdx for voxIdx in voxList]], 
                    names=['roi','vox'])
            
        # concatenate multiple statistical values in row direction
        dfStatroi = pd.concat([dfStatroi, dfStat], axis=0)
            
        # check unmatched number of voxel index
        if len(dfStatroi.columns) != len(dfStat.columns):
            sys.stderr.write('Unmatched number of voxels are found')
            sys.exit(1)            
    # end of statistical test loop

    # concatenate multiple rois in column
    dfStatAnatall = pd.concat([dfStatAnatall, dfStatroi], axis=1)

dfStatall = pd.concat([dfStatall, dfStatAnatall], axis=1)

# end of roi loop
print('done')

########################################################
# loading stimulus data
########################################################
print('\n====== Loading, curating, saving stimulus data ======')

# initialize DataFrame for all data (x run)
dfSall = pd.DataFrame(data=None, index=None, columns=None, dtype=None, copy=False)
dfTrialall = pd.DataFrame(data=None, index=None, columns=None, dtype=None, copy=False)
for idx, runIdx in enumerate(runList):

    loadFileName = stimPath + loadSfileList[idx]
    print('loading %s...' % loadFileName)

    # load mat-file (in version < 7.3)
    tmp = sio.loadmat(loadFileName)
    expLog = tmp['EXP'][0,0]

    # extract stim order type
    stimLabelOrder = expLog['label']

    # get number of unique stim
    nStimType = len(np.unique(stimLabelOrder))

    # get stimulus category name as short labels
    stimLabel = []
    for s in expLog['labelNames'][0]:
        [s1, s2, s3] = s[0].split('_',2)
        if s2 == 'toy': # perform minor correction due to naming
            s2 = 'toypoodle'
        stimLabel.append(s2.lower())

    # initialize stim index and rest index list
    stimIdx = []
    isiIdx = []
    prerestIdx = []
    postrestIdx = []

    # initialize blank vector and matrix to input binary event flag (length should match to volume length)
    eventVec = np.zeros((nTotalVol,1))
    stimLabelMat = np.zeros((nTotalVol,nStimType))
    restLabelMat = np.zeros((nTotalVol,3)) # prerest, rest, postrest
    trialLabelMat = np.zeros((nTotalVol,nStimType)) # to flag stim+isi (definition of "trial")

    # store stim and rest index that contain specified label
    stimIdx = [stimIdx for stimIdx, v in enumerate(expLog['eventLabelList']) if re.match(r'stim\d+',v[0][0])]
    isiIdx = [isiIdx for isiIdx, v in enumerate(expLog['eventLabelList']) if re.match(r'rest\d+',v[0][0])]
    prerestIdx = [prerestIdx for prerestIdx, v in enumerate(expLog['eventLabelList']) if re.match(r'^prerest$',v[0][0])]
    postrestIdx = [postrestIdx for postrestIdx, v in enumerate(expLog['eventLabelList']) if re.match(r'^postrest$',v[0][0])]

    # identify volume in which event occurred
    actualEventTime = expLog['actualEventOnsetList']
    actualEventVolByTR = np.round(actualEventTime/TR).astype(int) # round and cast to integer
    actualEventValidVol = actualEventVolByTR - nDiscardVol
    actualEventValidVol[actualEventValidVol < 0] = 0 # if some events have negative onset, clip them to 0
    actualEventTimeVolDiff = actualEventTime - actualEventVolByTR * TR # difference from the beginning of the volume

    # prepare column to put multiple label
    # basically prepare number of stimulus type columns and reassign higher categories
    for i, eventIdx in enumerate(stimIdx):            
        stimLabelMat[actualEventValidVol[eventIdx,0]:actualEventValidVol[eventIdx,1], stimLabelOrder[i]-1] = 1

    for i, eventIdx in enumerate(prerestIdx):
        restLabelMat[actualEventValidVol[eventIdx,0]:actualEventValidVol[eventIdx,1], 0] = 1

    for i, eventIdx in enumerate(isiIdx):
        restLabelMat[actualEventValidVol[eventIdx,0]:actualEventValidVol[eventIdx,1], 1] = 1

    for i, eventIdx in enumerate(postrestIdx):
        restLabelMat[actualEventValidVol[eventIdx,0]:actualEventValidVol[eventIdx,1], 2] = 1

    for i, eventIdx in enumerate(stimIdx):
        trialLabelMat[actualEventValidVol[eventIdx,0]:actualEventValidVol[eventIdx+1,1], stimLabelOrder[i]-1] = 1

    # concatenate stimulus event matrix
    stimMat = np.concatenate((stimLabelMat,trialLabelMat,restLabelMat), axis=1)
    
    # convert stimulus data into DataFrame in pandas format
    dfS = pd.DataFrame(stimMat)

    # define stim label index
    allStimLabel = hStimLabel + hTrialLabel + restLabel
    dfS.columns = pd.MultiIndex.from_tuples([tuple(c.split('_')) for c in allStimLabel])

    # extract trial index (per run) and volume index within each trial
    targetKey = np.setdiff1d(dfS.columns.get_level_values(0),'rest')
    trialDiff = np.sum(dfS[targetKey], axis=1).diff()
    trialStartIdxList = trialDiff[trialDiff.isnull() | (trialDiff > 0)].index.get_level_values(0)
 
    soaDur = np.diff(trialStartIdxList)
    soaDur = np.append(soaDur, len(dfS) - trialStartIdxList[-1])
    
    dfTrial = pd.DataFrame(np.ones((len(dfS),2))*-1)
    dfTrial.index = pd.MultiIndex.from_arrays(
                    [[runIdx-1] * len(dfS),
                    [volIdx for volIdx in range(len(dfS))]],
                    names=['run','vol'])

    dfTrial.columns = ['trial','trialVol']

    for idx, trialStartIdx in enumerate(trialStartIdxList):
        dfTrial.iloc[trialStartIdx:trialStartIdx+soaDur[idx],0] = idx
        dfTrial.iloc[trialStartIdx:trialStartIdx+soaDur[idx],1] = np.array(range(soaDur[idx]))

    # define time index
    dfS.index = pd.MultiIndex.from_arrays(
                [[runIdx-1] * len(stimMat), 
                [volIdx for volIdx in range(len(stimMat))], 
                dfTrial['trial'],
                dfTrial['trialVol']],
                names=['run','vol','trial','trialVol'])

    # concatenate multiple runs in row direction
    dfSall = pd.concat([dfSall, dfS], axis=0)

    dfTrialall = pd.concat([dfTrialall, dfTrial], axis=0)

    # check unmatched number of labels
    if len(dfSall.columns) != len(dfS.columns):
        sys.stderr.write('Unmatched number of stimulus labels are found')
        sys.exit(1)

# end of run loop
print('done')

########################################################
# loading response data
########################################################
print('\n====== Loading, curating, saving behavioral response ======')

# initialize response storing matrix
dfRall = pd.DataFrame(data=None, index=None, columns=None, dtype=None, copy=False)
for idx, runIdx in enumerate(runList):
    loadFileName = stimPath + loadRfileList[idx]
    print('loading %s...' % loadFileName)

    # load mat-file (in version < 7.3)
    tmp = sio.loadmat(loadFileName)
    expLog = tmp['EXP'][0,0]

    # extract fixation changing time
    taskTime = expLog['fixChangeTime'][0]
    respTime = expLog['responseLog']['elapsedTime'][0][0].squeeze()
    respButton = expLog['responseLog']['pressedButton'][0][0].squeeze()

    # corrections specific for 20190201 (because the last taskTime exactly matched to the end of run)
    taskTime = taskTime[taskTime < nTotalVolOrg*TR]

    # initialize blank vector and matrix to input binary event flag (length should match to volume length)
    eventVec = np.zeros((nTotalVol,1))
    taskTimeMat = np.zeros((nTotalVol, 2)) # task on/off boolean + minor time offset from the beginning of the volume
    respTimeMat = np.zeros((nTotalVol, 2)) # response on/off boolean + minor time offset from the beginning of the volume
    respButtonVec = ['n'] * nTotalVol # response button has character values, thus initialize as list separately from timing info

    # binning task and response time, and calculate the residual timing less than TR
    taskTimeVol = np.floor(taskTime/TR - nDiscardVol).astype(int)
    taskTimeVol[taskTimeVol < 0] = 0 
    taskTimeVolDiff = (taskTimeVol + nDiscardVol)*TR - taskTime

    respTime = respTime[~np.isnan(respTime)]        
    respTimeVol = np.floor(respTime/TR - nDiscardVol).astype(int)
    respTimeVol[respTimeVol < 0] = 0
    respTimeVolDiff = (respTimeVol + nDiscardVol)*TR - respTime
    
    # extract type of button subject pressed
    respButton = respButton[[i for i, idx in enumerate(respButton) if len(idx[0]) > 0]]

    # prepare column to put multiple labels
    for i, eventIdx in enumerate(taskTimeVol):
        taskTimeMat[eventIdx, 0] = 1
        taskTimeMat[eventIdx, 1] = taskTimeVolDiff[i]

    for i, eventIdx in enumerate(respTimeVol):
        respTimeMat[eventIdx, 0] = 1
        respTimeMat[eventIdx, 1] = respTimeVolDiff[i]
        
        respButtonVec[eventIdx] = respButton[i][0]

    # convert task and response time data into DataFrame of pandas format
    dfR = pd.DataFrame(np.concatenate((taskTimeMat, respTimeMat), axis=1))
    dfR['button'] = respButtonVec

    # define row and column label
    # add run and volume index as multi-level index (row direction)
    dfR.index = pd.MultiIndex.from_arrays(
                    [[runIdx-1] * len(dfR),
                    [volIdx for volIdx in range(len(dfR))],
                    dfTrialall.loc[pd.IndexSlice[runIdx-1,:],'trial'].values,
                    dfTrialall.loc[pd.IndexSlice[runIdx-1,:],'trialVol'].values],
                    names=['run','vol','trial','trialVol'])
    dfR.columns = respLabel
    
    # concatenate multiple runs in row direction
    dfRall = pd.concat([dfRall, dfR], axis=0)

    # check unmatched number of labels
    if len(dfRall.columns) != len(dfR.columns):
        sys.stderr.write('Unmatched number of response labels are found')
        sys.exit(1)

# end of run loop
print('done')

########################################################
# loading fMRI data
########################################################
print('\n====== Loading, curating, saving fMRI data ======')

# functional localizer ROI

# initialize DataFrame for all data (run x roi)
dfDall = pd.DataFrame(data=None, index=None, columns=None, dtype=None, copy=False)
for roiIdx in roiList:        
    print('\n=== roi index: %s ===' % roiIdx)        

    # initialize DataFrame for each roi        
    dfDroi = pd.DataFrame(data=None, index=None, columns=None, dtype=None, copy=False)
    for idx, runIdx in enumerate(runList):
        loadFileName = dataPath + loadDfileList[roiIdx-1][idx]
        print('loading %s...' % loadFileName)

        # loading fMRI data into DataFrame of pandas format
        dfD = pd.read_csv(loadFileName, header=None, sep=' ')
        
        dfD = dfD.T # transpose to volume x voxel dimension
        
        voxList = dfD.loc[0,:] # extract voxel index

        dfD = dfD.loc[nVoxPosIdx:, :] # remove rows representing voxel location

        # check number of volumes
        if len(dfD) != nTotalVol:
            sys.stderr.write('Number of volumes extracted from data is different from your expectation')
            sys.exit(1)

        # add run and volume index as multi-level index (row direction)
        dfD.index = pd.MultiIndex.from_arrays(
                    [[runIdx-1] * len(dfD), 
                    [volIdx for volIdx in range(len(dfD))],
                    dfTrialall.loc[pd.IndexSlice[runIdx-1,:],'trial'].values,
                    dfTrialall.loc[pd.IndexSlice[runIdx-1,:],'trialVol'].values],
                    names=['run','vol','trial','trialVol'])

        # add roi and voxel indices as multi-level index (column direction)
        dfD.columns = pd.MultiIndex.from_arrays(
                    [[roiNameList[roiIdx-1]] * len(dfD.columns), 
                    [voxIdx for voxIdx in voxList]], 
                    names=['roi','vox'])
        
        # concatenate multiple runs in row direction
        dfDroi = pd.concat([dfDroi, dfD], axis=0)
            
        # check unmatched number of voxel index
        if len(dfDroi.columns) != len(dfD.columns):
            sys.stderr.write('Unmatched number of voxels are found')
            sys.exit(1)            
    # end of run loop

    # concatenate multiple rois in column
    dfDall = pd.concat([dfDall, dfDroi], axis=1)

    # check unmatched number of volumes
    if len(dfDall) != len(dfDroi):
        sys.stderr.write('Unmatched number of volumes are found')
        sys.exit(1)
# end of roi loop

# anatomical ROI

dfDallAnat = pd.DataFrame(data=None, index=None, columns=None, dtype=None, copy=False)
for anatRoiIdx, roiMaskVal in enumerate(anatRoiList):        
    print('\n=== anat roi index: %s ===' % anatRoiIdx)        

    # initialize DataFrame for each roi        
    dfDroi = pd.DataFrame(data=None, index=None, columns=None, dtype=None, copy=False)
    for idx, runIdx in enumerate(runList):
        loadFileName = anatDataPath + loadDanatfileList[anatRoiIdx][idx]
        print('loading %s...' % loadFileName)

        # loading fMRI data into DataFrame of pandas format
        dfD = pd.read_csv(loadFileName, header=None, sep=' ')
        
        dfD = dfD.T # transpose to volume x voxel dimension
        
        voxList = dfD.loc[0,:] # extract voxel index

        dfD = dfD.loc[nVoxPosIdx:, :] # remove rows representing voxel location

        # check number of volumes
        if len(dfD) != nTotalVol:
            sys.stderr.write('Number of volumes extracted from data is different from your expectation')
            sys.exit(1)

        # add run and volume index as multi-level index (row direction)
        dfD.index = pd.MultiIndex.from_arrays(
                    [[runIdx-1] * len(dfD), 
                    [volIdx for volIdx in range(len(dfD))],
                    dfTrialall.loc[pd.IndexSlice[runIdx-1,:],'trial'].values,
                    dfTrialall.loc[pd.IndexSlice[runIdx-1,:],'trialVol'].values],
                    names=['run','vol','trial','trialVol'])

        # add roi and voxel indices as multi-level index (column direction)
        dfD.columns = pd.MultiIndex.from_arrays(
                    [[anatRoiNameList[anatRoiIdx]] * len(dfD.columns), 
                    [voxIdx for voxIdx in voxList]], 
                    names=['roi','vox'])

        # concatenate multiple runs in row direction
        dfDroi = pd.concat([dfDroi, dfD], axis=0)
            
        # check unmatched number of voxel index
        if len(dfDroi.columns) != len(dfD.columns):
            sys.stderr.write('Unmatched number of voxels are found')
            sys.exit(1)            
    # end of run loop

    # concatenate multiple rois in column
    dfDallAnat = pd.concat([dfDallAnat, dfDroi], axis=1)
                
    # check unmatched number of volumes
    if len(dfDallAnat) != len(dfDroi):
        sys.stderr.write('Unmatched number of volumes are found')
        sys.exit(1)
# end of roi loop

dfDall = pd.concat([dfDall, dfDallAnat], axis=1)

print('done')

########################################################
# downsampling if necessary
########################################################
dsMask = dfDall.index.get_level_values(trialVolLevel)%downSampleFactor == 0
dfDallDSTmp = dfDall.loc[pd.IndexSlice[:,:,:,dsMask],:].copy()
dfRallDS = dfRall.loc[pd.IndexSlice[:,:,:,dsMask],:].copy()
dfSallDS = dfSall.loc[pd.IndexSlice[:,:,:,dsMask],:].copy()

dfDallDS = pd.DataFrame(data=None, index=None, columns=None, dtype=None, copy=False)
for idx, runIdx in enumerate(runList):
    dfDStmp = dfDallDSTmp.loc[pd.IndexSlice[runIdx-1,:],:].copy()
    dsRunLength = dfDStmp.shape[0]
    trialVolLeveIdx = dfDStmp.index.get_level_values(trialVolLevel)

    if np.any(np.asarray(trialVolLeveIdx%downSampleFactor)):
        sys.stderr.write('indexing is not identical for dfDall, dfSall, and dfRall')    
        sys.exit(1)
    else:
        dfDStmp.index = pd.MultiIndex.from_arrays(
                        [dfDStmp.index.get_level_values(runLevel),
                        list(range(dsRunLength)),
                        dfDStmp.index.get_level_values(trialLevel),
                        trialVolLeveIdx/downSampleFactor],
                        names=['run','vol','trial','trialVol'])

        # concatenate multiple runs in row direction
        dfDallDS = pd.concat([dfDallDS, dfDStmp], axis=0)
    
dfRallDS.index = dfDallDS.index
dfSallDS.index = dfDallDS.index


dfDall = dfDallDS.copy()
dfRall = dfRallDS.copy()
dfSall = dfSallDS.copy()

########################################################
# setting parameter set
########################################################
print('\n====== Setting parameters ======')

varNameDict = globals()

paramDict = {}
for key in paramKeys:
    paramDict[key] = varNameDict[key]

srParam = pd.Series(paramDict)
print('done')

########################################################
# saving all dataset with parameters
########################################################

# check if indexing is identical
if ~(dfSall.index == dfDall.index).all() | ~(dfRall.index == dfDall.index).all():
    sys.stderr.write('indexing is not identical for dfDall, dfSall, and dfRall')
    sys.exit(1)  

# save data and parameters while keeping the hierarchical structure
if saveMode == 'dd':
    print('\n====== Saving data and parameters by deepdish into HDF5 format ======')
    # deepdish module. all variables defined in dictionaries are represented by HDF5 groups
    # see https://deepdish.readthedocs.io/en/latest/index.html
    dictAll = {'fmri':dfDall, 'stim':dfSall, 'resp':dfRall, 'param':paramDict}
    dd.io.save(saveFileName, dictAll)

elif saveMode == 'pd':
    print('\n====== Saving data and parameters by HDFStore into HDF5 format ======')
    with pd.HDFStore(saveFileName,fileMode) as f:
        # ordinary pandas-compatible HDFStore.put method
        # NOTE: this may cause pickling of variables
        f.put('fmri', dfDall, format='fixed')
        f.put('stat', dfStatall, format='fixed') 
        f.put('stim', dfSall, format='fixed') 
        f.put('resp', dfRall, format='fixed') 
        f.put('param', srParam, format='fixed')

elif saveMode == 'separate':
    print('\n====== Saving data by HDFStore into HDF5 format and parameters into json format separately ======')
    with pd.HDFStore(saveFileName,fileMode) as f:
        # use ordinary pandas-compatible HDFStore.put method for data
        f.put('fmri', dfDall, format='fixed')
        f.put('stat', dfStatall, format='fixed') 
        f.put('stim', dfSall, format='fixed') 
        f.put('resp', dfRall, format='fixed') 
    
    # use json dump method for parameters with mixed types
    with open(saveParamFileName, fileMode) as f:
        js.dump(paramDict, f, indent=2)

else:
    sys.stderr.write('Unexpected option was specified for saveMode')
    sys.exit(1)  
print('done')

print('\n====== all set for your dataset structure ======')
# end
