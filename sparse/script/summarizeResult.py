# summarizeResult.py --- summarize the result of SLR analysis
#
# The script was originally written by 
# Kenshu Koiso (k.koiso@maastrichtuniversity.nl)
# and modified by Yoichi Miyawaki (yoichi.miyawaki@uec.ac.jp)
#

import numpy as np
import matplotlib.pyplot as plt
import nibabel as nib
import os
from scipy import stats
import pandas as pd

rootPath = '../'
sbjList = ['S2', 'S3', 'S6', 'S7', 'S8', 'S10', 'S12', 'S14']

savePath = os.path.join(rootPath, 'swiSummary')
os.makedirs(savePath, exist_ok=True)

# path setup for decoding result subdirectory
decodeSubdir = (
    'result.thrs1p/'
    'mask_intact_vs_scramble_tstat_onesided_p0001_clusterNN1vx40_GlasserMasked/'
    'decode_indvGM/HVC/voxel.top400/super.runmeanNorm'
)

# Determine the shortest time course across subjects
tLists = []

for sbj in sbjList:
    decodeFile = os.path.join(
        rootPath, 'results_sparse', sbj, decodeSubdir,
        f'{sbj}_trMammal_vs_trVehicle_nVolWin3both_winAvrtAvr.npz'
    )

    data = np.load(decodeFile)
    tLists.append(data['tList'])

nTime = min(len(t) for t in tLists)

# Confirm that time points are identical across subjects
if not all(np.array_equal(t[:nTime], tLists[0][:nTime]) for t in tLists):
    raise ValueError("tList mismatch across subjects")

tList = tLists[0][:nTime]

print(f'Number of time points: {nTime}')
print(f'Time range: {tList[0]} - {tList[-1]}')

# Initialize arrays
venousRatioMatAll = np.zeros((nTime, 0))
chosenVoxelNumMatAll = np.zeros((nTime, 0))
chosenVoxelUnionNumMatAll = np.zeros((nTime, 0))
chosenVoxelUnionCountMeanMatAll = np.zeros((nTime, 0))
chosenVoxelUnionCountStdMatAll = np.zeros((nTime, 0))
decScoreAll = np.zeros((nTime, 0))

for sbj in sbjList:

    # parameter setup
    thr1 = '150'

    if sbj == 'S3' or sbj == 'S10':
        thr2 = '01'
    else :
        thr2 = '015'

    decodePath = os.path.join(rootPath, 'results_sparse', sbj, decodeSubdir)
    decodeFile = os.path.join(decodePath, f'{sbj}_trMammal_vs_trVehicle_nVolWin3both_winAvrtAvr.npz')
    slrFile = os.path.join(decodePath, f'{sbj}_chosenvoxel_SLR_SelectedRatio_S1_runmean_maskOpening1.nii.gz')

    swiFile = os.path.join(rootPath, 'processed', sbj,
                               f'{sbj}_venousratio_thr{thr1}_{thr2}_SLRGrid_runmean_maskOpening1.nii.gz')
            
    # Load SWI venous ratio and convert the value
    swi = nib.load(swiFile)
    swi = swi.get_data()
    swi = swi.reshape(-1)
    print(swi.max(), swi.min(), swi.mean())
    swi = swi/10000 # to make it up to 1

    slr = nib.load(slrFile)
    slr = slr.get_data()

    if slr.shape[3] < nTime:
        raise ValueError(f"SLR time course too short: {sbj}")

    # load decoding score data and calculate mean score across runs
    SLRMat = np.load(decodeFile)
    decScoreMat = SLRMat['cvTestScoreMat']
    decScore = np.mean(decScoreMat, axis=0)
    decScore = decScore[:nTime]

    decScoreAll = np.concatenate((decScoreAll, decScore[:,np.newaxis]),axis=1)

    venousRatioMat = np.zeros(0)
    chosenVoxelNumMat = np.zeros(0)
    chosenVoxelUnionNumMat = np.zeros(0)
    chosenVoxelUnionCountMeanMat = np.zeros(0)
    chosenVoxelUnionCountStdMat = np.zeros(0)

    for t in range(nTime):
        slr_t = slr[:,:,:,t]
        slr_t = slr_t.reshape(-1)
        
        # select voxels chosen in at least 50% of CV folds
        chosenVoxel = slr_t >= 0.5
        chosenVoxelUnion = slr_t > 0

        venousRatio = swi[chosenVoxel]
        venousRatio_t = np.mean(venousRatio)
        venousRatioMat = np.append(venousRatioMat, venousRatio_t)
        chosenVoxelNumMat = np.append(chosenVoxelNumMat, np.sum(chosenVoxel))
        chosenVoxelUnionNumMat = np.append(chosenVoxelUnionNumMat, np.sum(chosenVoxelUnion))
        chosenVoxelUnionCountMeanMat = np.append(chosenVoxelUnionCountMeanMat, np.mean(slr_t[chosenVoxelUnion]))
        chosenVoxelUnionCountStdMat = np.append(chosenVoxelUnionCountStdMat, np.std(slr_t[chosenVoxelUnion], ddof=1))

    venousRatioMatAll = np.concatenate((venousRatioMatAll, venousRatioMat[:,np.newaxis]),axis=1)
    chosenVoxelNumMatAll = np.concatenate((chosenVoxelNumMatAll, chosenVoxelNumMat[:,np.newaxis]),axis=1)
    chosenVoxelUnionNumMatAll = np.concatenate((chosenVoxelUnionNumMatAll, chosenVoxelUnionNumMat[:,np.newaxis]),axis=1)
    chosenVoxelUnionCountMeanMatAll = np.concatenate((chosenVoxelUnionCountMeanMatAll, chosenVoxelUnionCountMeanMat[:,np.newaxis]),axis=1)
    chosenVoxelUnionCountStdMatAll = np.concatenate((chosenVoxelUnionCountStdMatAll, chosenVoxelUnionCountStdMat[:,np.newaxis]),axis=1)

### save data
df_venous = pd.DataFrame(venousRatioMatAll, index=tList, columns=sbjList)
df_venous.to_csv(os.path.join(savePath, 'venousRatioMatAll.csv'))
df_score = pd.DataFrame(decScoreAll*100, index=tList, columns=sbjList)
df_score.to_csv(os.path.join(savePath, 'scoreMatAll.csv'))
df_chosen = pd.DataFrame(chosenVoxelNumMatAll, index=tList, columns=sbjList)
df_chosen.to_csv(os.path.join(savePath, 'chosenVoxelNumMatAll.csv'))
df_chosenUnion = pd.DataFrame(chosenVoxelUnionNumMatAll, index=tList, columns=sbjList)
df_chosenUnion.to_csv(os.path.join(savePath, 'chosenVoxelUnionNumMatAll.csv'))
df_chosenUnionCountMean = pd.DataFrame(chosenVoxelUnionCountMeanMatAll, index=tList, columns=sbjList)
df_chosenUnionCountMean.to_csv(os.path.join(savePath, 'chosenVoxelUnionCountMeanMatAll.csv'))
df_chosenUnionCountStd = pd.DataFrame(chosenVoxelUnionCountStdMatAll, index=tList, columns=sbjList)
df_chosenUnionCountStd.to_csv(os.path.join(savePath, 'chosenVoxelUnionCountStdMatAll.csv'))

# convert venous ratio to z-score
zVenousRatioMatAll = stats.zscore(venousRatioMatAll, axis=0, ddof=1)

# calc mean and sd
zVenousRatioMatAllMean = np.mean(zVenousRatioMatAll, axis=1)
zVenousRatioMatAllStd = np.std(zVenousRatioMatAll, axis=1, ddof=1)
scoreAllMean = np.mean(decScoreAll*100, axis=1)
scoreAllStd = np.std(decScoreAll*100, axis=1, ddof=1)

# make summary plots
plt.figure()
plt.plot(tList, zVenousRatioMatAllMean,color='black')
plt.fill_between(tList, 
                 zVenousRatioMatAllMean + zVenousRatioMatAllStd, 
                 zVenousRatioMatAllMean - zVenousRatioMatAllStd, 
                 alpha=0.2,color='black',edgecolor='none')
plt.title('VenousRatio (z-score norm) mean across all subjects')
plt.xlabel('Time [s]')
plt.ylabel('Venous Ratio (z-score)')
saveFigureFile = os.path.join(savePath, 'venousRatio_allsbj.pdf')
plt.savefig(saveFigureFile)

plt.figure()
plt.plot(tList, scoreAllMean, color='black')
plt.fill_between(tList, 
                 scoreAllMean + scoreAllStd, 
                 scoreAllMean - scoreAllStd, 
                 alpha=0.2, color='black',edgecolor='none')
plt.title('Score mean across all subjects')
plt.xlabel('Time [s]')
plt.ylabel('Decoding accuracy [%]')
saveFigureFile = os.path.join(savePath, 'decodingScore_allsbj.pdf')
plt.savefig(saveFigureFile)

plt.figure()
plt.scatter(scoreAllMean,zVenousRatioMatAllMean)
plt.xlabel('Decoding accuracy [%]')
plt.ylabel('Venous Ratio (z-score)')
p = stats.pearsonr(scoreAllMean, zVenousRatioMatAllMean)
p = np.round(p, decimals=5)
plt.xlim(40,100)
plt.text(45,-1,f'Pearson r: {p[0]:.5f}, p: {p[1]:.5f}', fontsize=8)
saveFigureFile = os.path.join(savePath, 'scatterCorrelation_allsbj.pdf')
plt.savefig(saveFigureFile)


chosenVoxelRatio = chosenVoxelNumMatAll/chosenVoxelUnionNumMatAll
chosenVoxelRatioMean = chosenVoxelRatio.mean(axis=1)
chosenVoxelRatioStd = chosenVoxelRatio.std(axis=1, ddof=1)

plt.figure()
plt.plot(tList, chosenVoxelRatioMean, color='black')
plt.fill_between(tList, 
                 chosenVoxelRatioMean + chosenVoxelRatioStd, 
                 chosenVoxelRatioMean - chosenVoxelRatioStd, 
                 alpha=0.2, color='black',edgecolor='none')
plt.title('Chosen Voxel Ratio mean across all subjects')
plt.xlabel('Time [s]')
plt.ylabel('Chosen Voxel Ratio')
plt.ylim(0.15, 0.4)
saveFigureFile = os.path.join(savePath, 'chosenVoxelRatio_allsbj.pdf')
plt.savefig(saveFigureFile)


