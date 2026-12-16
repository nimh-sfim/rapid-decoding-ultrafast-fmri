import numpy as np
from scipy.stats import binom
import sys

def bichance(sampleSize, prob, alpha, side, verbose=True):
    ''' calculate chance level of one-sided binomial test from sample size '''
    
    x = np.arange(sampleSize + 1)

    if side == 'one-sided':
        thres = np.min(np.nonzero(binom.cdf(x, sampleSize, prob) > 1-alpha))
    else:
        sys.exit('Error: wrong side mode')

    chanceRate = thres/sampleSize
    if verbose:
        print('Chance level (in libRapidDecode): %.3f' % chanceRate)
    return chanceRate, thres

# end