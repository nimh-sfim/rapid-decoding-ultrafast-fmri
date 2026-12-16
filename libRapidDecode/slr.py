# slr.py
#
# Originally written by Tomohiro Nishino, The University of Electro-Communications
#
# Implemented in Python with reference to the SLR toolbox:
# https://bicr.atr.jp/~oyamashi2/SLR_WEB.html
# Copyright (c) 2009, Okito Yamashita, ATR CNS, oyamashi@atr.jp.
#
# This program is free software, distributed under the terms of the
# GNU General Public License as published by the Free Software Foundation.

import sys

import numpy
from sklearn.base import BaseEstimator
from sklearn.base import ClassifierMixin
from sklearn.multiclass import OneVsOneClassifier
from sklearn.multiclass import OneVsRestClassifier
from sklearn.utils import check_X_y


class SLR(BaseEstimator, ClassifierMixin):

    """Learning parameters of ARD-sparse logistic regression model.

    The likelihood function is approximated by Gaussian distribution using
    variational parameters. The implementation based on SLR toolbox,
    specifically slr_learning_var2.m

    Parameters
    ----------
        max_iter: int
            Hard limit on iterations within solver.
        max_rel: int
            Truncation criteria. Parameters whose relevance paramater ``rel``
            is larger than this value are eliminated from the further
            iterations.
        multi_class: string, ``ovr`` or ``ovo`` (default=``ovr``)
            Determines the multi-class strategy if y contains more than two
            classes. ``ovr`` trains n_classes one-vs-rest classifiers, while
            ``ovo`` trains n_classes one-vs-one classifiers.
        verbose: bool
            Enable verbose output.

    Attributes
    ----------
        coef_:
            Weights assigned to the features (coefficients in the primal
            problem).
        intercept_:
            Constants in decision function.
    """

    def __init__(self, max_iter=150, max_rel=1e+8, multi_class='ovr',
                 verbose=False):
        self.max_iter = max_iter
        self.max_rel = max_rel
        self.multi_class = multi_class
        self.verbose = verbose

    def _fit(self, X, y):
        n, p = X.shape
        y = 2 * y[:, None] - 1

        eff_idx = numpy.arange(p)
        rel = numpy.ones((p, 1), dtype=numpy.complex128)
        var = 2 * numpy.ones((n, 1), dtype=numpy.complex128)
        w_eff = numpy.zeros((p, 1), dtype=numpy.complex128)
        solver = _pp_inv_solver if p <= n else _nn_inv_solver
        eff_idx_size = eff_idx.size

        for i in range(self.max_iter):
            rel_eff = rel[eff_idx, :]
            X_eff = X[:, eff_idx]
            lam = 0.25 * numpy.tanh(var * 0.5) / var

            w_eff, rel_eff, var = solver(rel_eff, X_eff, y, lam)

            if i < self.max_iter - 1:
                rel[eff_idx, :] = rel_eff
                eff_idx = numpy.where(rel < self.max_rel)[0]

            if self.verbose and eff_idx_size != eff_idx.size:
                eff_idx_size = eff_idx.size
                sys.stdout.write(
                    '\rSLR learning: {} iterations, {} features are remained'
                    .format(i + 1, eff_idx_size))
                sys.stdout.write('    ')
                sys.stdout.flush()

        if self.verbose:
            sys.stdout.write(
                '\rSLR learning: {} iterations, {} features are remained\n'
                .format(i + 1, eff_idx_size))

        self.coef_ = numpy.zeros((p, 1), dtype=numpy.complex128)
        self.coef_[eff_idx, :] = w_eff
        self.intercept_ = None

        return self

    def fit(self, X, y):
        """Fit the model according to the given training data.

        Parameters
        ----------
        X: array-like, shape = [n_samples, n_features]
            Training vector, where n_samples in the number of samples and
            n_features is the number of features.
        y: array-like, shape = [n_samples]
            Target vector relative to ``X``.

        Returns
        -------
        self: object
            Returns self.
        """
        X, y = check_X_y(X, y, dtype=numpy.float64, order='C')
        self.classes_ = numpy.unique(y)
        n_classes = len(self.classes_)

        if n_classes < 2:
            raise ValueError("Need 2 or more classes.")
        elif n_classes == 2:
            t = numpy.zeros(y.shape)
            t[y == self.classes_[1]] = 1
            return self._fit(X, t)
        else:
            if self.multi_class == 'ovr':
                self.multi_ = OneVsRestClassifier(self)
            elif self.multi_class == 'ovo':
                self.multi_ = OneVsOneClassifier(self)
            else:
                raise ValueError(
                    'Unsupported classifier type: {}'.format(self.multi_class))
            self.multi_.fit(X, y)
            return self

    def predict_proba(self, X):
        """Compute probabilities of possible outcomes for samples in ``X``.

        Parameters
        ----------
        X: array-like, shape = [n_samples, n_features]
            Samples.

        Returns
        -------
        T: array-like, shape = [n_samples, n_classes]
            Returns the probability of the sample for each class in
            the model. The columns correspond to the classes in sorted
            order, as they appear in the attribute `classes_`.
        """
        proba = 1 / (1 + numpy.exp(-X.dot(self.coef_).real))
        return numpy.hstack([1 - proba, proba])

    def predict(self, X):
        """Predict class labels for samples in ``X``.

        Parameters
        ----------
        X: array-like, shape = [n_samples, n_features]
            Samples.

        Returns
        -------
        C: array, shape = [n_samples]
            Predicted class label per sample.
        """
        if len(self.classes_) == 2:
            return X.dot(self.coef_).ravel() > 0
        else:
            return self.multi_.predict(X)


def _pp_inv_solver(rel_eff, X_eff, y, lam):
    X_eff_T = numpy.conjugate(X_eff.T)
    H_eff = numpy.diagflat(rel_eff) + 2 * X_eff_T.dot(lam * X_eff)
    S_eff = numpy.linalg.inv(H_eff)

    w_eff = 0.5 * S_eff.dot(X_eff_T).dot(y)
    rel_eff = (1 - rel_eff * numpy.diag(S_eff)[:, None]) / w_eff ** 2
    var = numpy.lib.scimath.sqrt(X_eff.dot(w_eff) ** 2 + numpy.sum(
        X_eff * (X_eff.dot(S_eff)), axis=1, keepdims=True))

    return w_eff, rel_eff, var


def _nn_inv_solver(rel_eff, X_eff, y, lam):
    rel_inv = 1 / rel_eff
    lam_inv = 1 / lam
    rel_X = rel_inv * numpy.conjugate(X_eff.T)
    X_rel_X = X_eff.dot(rel_X)

    C = 0.5 * numpy.diagflat(lam_inv) + X_rel_X
    C_inv = numpy.linalg.inv(C)

    b = numpy.zeros(rel_eff.shape, dtype=numpy.complex128)
    rel_X_T = numpy.conjugate(rel_X.T)
    for j in range(rel_eff.shape[0]):
        b[j, :] = rel_X[j, :].dot(C_inv).dot(rel_X_T[:, j])

    dS_eff = rel_inv - b
    lam_inv_y = lam_inv * y

    w_eff = 0.25 * rel_X.dot(C_inv).dot(lam_inv_y)
    rel_eff = (1 - rel_eff * dS_eff) / w_eff ** 2
    var = numpy.lib.scimath.sqrt(X_eff.dot(w_eff) ** 2 + 0.5 * numpy.diag(
        X_rel_X.dot(C_inv).dot(numpy.diagflat(lam_inv)))[:, None])

    return w_eff, rel_eff, var
