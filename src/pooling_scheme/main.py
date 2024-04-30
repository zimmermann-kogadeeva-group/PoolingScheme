#!/usr/bin/env python

import ast
from itertools import combinations
import json
import numpy as np
from os import path
import pandas as pd
from scipy.spatial.distance import pdist, cdist, squareform
import sys


def cap_scheme(scheme, cap):
    """Alternative method to cap a pooling scheme"""
    # cap = max column total
    sums = np.sum(scheme, axis=0)
    while np.any(sums > cap):
        pos_with_max = np.array([sums > cap], dtype=int)
        dists = cdist(scheme, pos_with_max, metric="sqeuclidean")
        scheme = np.delete(scheme, np.argmin(dists), axis=0)
        sums = np.sum(scheme, axis=0)
    return scheme


def check_scheme(scheme, overlap):
    r = np.sum(scheme, axis=1)
    if not np.all(r[0] == r):
        print("Number of non-zero entries is not the same in all rows")
        return False

    cond = pdist(scheme, "sqeuclidean") >= 2 * (r[0] - overlap)
    if not np.all(cond):
        rows = np.array(np.where(np.triu(squareform(~cond)))).transpose()
        print(f"The following rows overlap more than specified:\n{rows}")
        return False

    return True


def read_header(filename):
    with open(filename, "r") as fh:
        return ast.literal_eval(fh.readlines(1)[0].strip("# \n"))


def get_max(array):
    return (np.argmax(array), np.amax(array))


def get_optimal_scheme(data, num_drugs):
    if type(data) is dict:
        data = [data]
    ns = np.array([x["num_pools"] for x in data])
    sizes = np.array([get_max(x["sizes"]) for x in data], dtype=int)

    possible_n = ns[sizes[:, 1] >= num_drugs]
    if len(possible_n) > 0:
        n = np.amin(possible_n)
        idx = np.where(ns == n)[0][0]

        keys = ["num_pools", "num_repl", "overlap", "alg", "cap", "seed"]
        header = {x: data[idx][x] for x in keys}
        header["start_idx"] = sizes[idx, 0]
        return header
    else:
        return None


class Schemes(object):
    def __init__(self, num_pools, num_repl, overlap, cap=None, **kwargs):
        self.__pools__ = num_pools
        self.__repl__ = num_repl
        self.__m__ = overlap
        self.__cap__ = cap

        self.pos = None
        if "possible" in kwargs:
            self.pos = kwargs["possible"]
        else:
            self.pos = self.get_possible()

        self.__seed__ = None
        if "seed" in kwargs and kwargs["seed"] is not None:
            self.__seed__ = int(kwargs["seed"])
            rng = np.random.default_rng(self.__seed__)
            rng.shuffle(self.pos, axis=0)

        num_repl = np.sum(self.pos, axis=1)
        error = "Sum along rows should be the same in all rows"
        assert np.all(num_repl == num_repl[0]), error
        error = (
            "Number of replicates in `possible` parameter "
            "is not the same as in `num_repl` parameter"
        )
        assert num_repl[0] == self.__repl__, error

    def get_possible(self):
        col_idxs = combinations(range(self.__pools__), self.__repl__)
        col_idxs = np.array(list(col_idxs))

        row_idxs = np.arange(col_idxs.shape[0]).reshape(-1, 1)
        row_idxs = np.repeat(row_idxs, self.__repl__, axis=1)

        possible = np.zeros([col_idxs.shape[0], self.__pools__])
        possible[row_idxs, col_idxs] = 1
        return possible

    def __get_dist__(self, arr, vec):
        return np.sum((arr - vec) % 2, axis=1)

    def __normal__(self, start_idx=0):
        new_scheme = self.pos[start_idx].reshape(1, -1)

        for i in np.arange(len(self.pos)):
            dists = self.__get_dist__(new_scheme, self.pos[i])
            if np.amax(self.__repl__ - dists / 2) <= self.__m__:
                temp = np.vstack([new_scheme, self.pos[i]])
                if self.__cap__ is not None and np.any(
                    np.sum(temp, axis=0) > self.__cap__
                ):
                    continue
                new_scheme = temp
        return new_scheme

    def __greedy__(self, start_idx=0):
        possible = self.pos
        new_scheme = possible[start_idx].reshape(1, -1)
        _diffs = cdist(possible, new_scheme, "sqeuclidean")
        _cond = np.all(self.__repl__ - _diffs / 2 <= self.__m__, axis=1)
        _diffs = _diffs[_cond, :]

        while len(_diffs) > 0:
            possible = possible[_cond]
            idx = np.argmax(np.sum(_diffs, axis=1))

            new_scheme = np.vstack([new_scheme, possible[idx]])
            _diffs = cdist(possible, new_scheme, "sqeuclidean")
            _cond = np.all(self.__repl__ - _diffs / 2 <= self.__m__, axis=1)

            if self.__cap__ is not None:
                sums = np.sum(new_scheme, axis=0)
                _cond2 = np.all(
                    possible[:, np.where(sums >= self.__cap__)[0]] == 0, axis=1
                )
                _cond = _cond & _cond2

            _diffs = _diffs[_cond]
        return new_scheme

    def get_new_scheme(
        self,
        start_idx=0,
        alg="normal",
        check=False,
        save=None,
        num_drugs=None,
        **kwargs,
    ):
        new_scheme = getattr(self, f"__{alg}__")(start_idx)
        metadata = {
            "num_pools": self.__pools__,
            "num_repl": self.__repl__,
            "overlap": self.__m__,
            "alg": alg,
            "start_idx": start_idx,
            "cap": self.__cap__,
            "seed": self.__seed__,
            "save": save,
        }
        if check and not check_scheme(new_scheme, self.__m__):
            new_scheme = None
        if save is not None:
            save_scheme = np.array([[]]) if new_scheme is None else new_scheme
            if num_drugs is not None:
                cutoff = min(num_drugs, save_scheme.shape[0])
                save_scheme = save_scheme[:cutoff]
            cols = [f"Pool {i+1}" for i in range(save_scheme.shape[1])]
            rows = [f"Drug {i+1}" for i in range(save_scheme.shape[0])]
            save_scheme = pd.DataFrame(save_scheme, index=rows, columns=cols)
            with open(save, "w") as fh:
                fh.write("# " + str(metadata) + "\n")
                save_scheme.to_csv(fh)

        return new_scheme, metadata

    def get_all_sizes(self, alg="normal", save=None, **kwargs):
        sizes = [
            len(self.get_new_scheme(i, alg, False)) for i in range(self.pos.shape[0])
        ]
        data = {
            "num_pools": self.__pools__,
            "num_repl": self.__repl__,
            "overlap": self.__m__,
            "alg": alg,
            "cap": self.__cap__,
            "seed": self.__seed__,
            "save": save,
            "sizes": sizes,
        }

        if save is not None:
            with open(save, "w") as fh:
                json.dump(data, fh)
        return data
