import numpy as np
from pyspecdata import nddata


def make(values, dims=("x", "y")):
    d = nddata(np.array(values, dtype=float), list(dims))
    for j in dims:
        d.setaxis(j, np.arange(d.shape[j], dtype=float))
    return d


def test_nddata_mask():
    d = make([[4, -1], [9, -4]])
    d[d < 0] = 0
    assert np.array_equal(d.data, [[4, 0], [9, 0]])


def test_nddata_mask_aligned_by_dimension_name():
    d = make([[4, -1, 2], [9, -4, -3]])
    d[(d < 0).C.reorder(["y", "x"])] = 0
    assert np.array_equal(d.data, [[4, 0, 2], [9, 0, 0]])
