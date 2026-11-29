import numpy as np
import logging
import warnings
from pysnptools.standardizer import Standardizer
import pysnptools.util as pstutil


class UnitTrained(Standardizer):
    """A :class:`.Standardizer` to unit standardize one set of SNP data based on the mean and stddev of another set of SNP data.
    NaN values are then filled with zero.

    Known SNP IDs can be selected or reordered; unknown IDs raise KeyError, and
    selecting or reordering with repeated training IDs raises ValueError.
    Training moments are reused without refitting. Infinite stored deviation
    marks a training constant and zeros later values, including varying ones;
    every other deviation must be finite and positive, also in the SNP dtype
    (float32 can underflow a tiny one or overflow a large one). Invalid
    deviations raise ValueError before values change. Stats may be NumPy or,
    for CuPy SNP values, CuPy.
    See :class:`.Standardizer` and :doc:`/gpu` for complete examples.

    **Constructor:**
        :Parameters: * **sid** (*array of strings*) -- Training SNP IDs, in order. IDs must be unique
                       unless the target matches them exactly, in the same order.
                     * **stats** (*ndarray of float*) -- Shape (sid_count, 2), training means and population stddevs.

    >>> from pysnptools.standardizer import Unit
    >>> from pysnptools.snpreader import Bed
    >>> from pysnptools.util import example_file # Download and return local file name
    >>> bedfile = example_file("tests/datasets/all_chr.maf0.001.N300.*","*.bed")
    >>> train = Bed(bedfile,count_A1=False)[1:,:].read() # read SNP values for all but the first iid
    >>> _, unittrained = train.standardize(Unit(),return_trained=True) #Unit standardize and remember the mean and stddev of each sid
    >>> print(unittrained.stats[:5,:]) #Print the means and stddev of the first five sids
    [[...1.94983278  0.21828988]
     [...1.96989967  0.17086341]
     [...1.84280936  0.39057474]
     [...1.99665552  0.0577347 ]
     [...1.97658863  0.15120608]]
    >>> test = Bed(bedfile,count_A1=False)[0,:].read() # read SNP values for the first iid
    >>> test = test.standardize(unittrained) # Use the mean and stddev of the train data to unit standardize the test data.
    >>> print('{0:.6f}'.format(test.val[0,0]))
    0.229819
    """

    # !!might want to add code so that can check that sids are in the same order for both test and train
    def __init__(self, sid, stats):
        super(UnitTrained, self).__init__()
        self.sid = sid
        self.stats = stats
        self.sid_to_index = None

    def __repr__(self):
        return "{0}(stats={1},sid={2})".format(
            self.__class__.__name__, self.stats, self.sid
        )

    @property
    def is_constant(self):
        return True

    def standardize(
        self,
        snps,
        block_size=None,
        return_trained=False,
        force_python_only=False,
        num_threads=None,
    ):
        """Apply the training moments in place on the target array device.

        See :meth:`.Standardizer.standardize` for options and :doc:`/gpu` for
        examples. SnpData IDs are mapped to training statistics; missing IDs raise
        KeyError. Returns the input, or (input, self) with return_trained=True."""
        if block_size is not None:
            warnings.warn(
                "block_size is deprecated (and not needed, since standardization is in-place",
                DeprecationWarning,
            )

        if hasattr(snps, "val"):
            val = snps.val
            if len(self.sid) == len(snps.sid) and np.array_equal(self.sid, snps.sid):
                stats = self.stats
            else:
                if self.sid_to_index is None:
                    sid_to_index = {
                        sid: index for index, sid in enumerate(self.sid)
                    }
                    if len(sid_to_index) != len(self.sid):
                        # A repeated ID would silently select one column's moments for all copies.
                        _, counts = np.unique(np.asarray(self.sid), return_counts=True)
                        repeated = np.unique(np.asarray(self.sid))[counts > 1]
                        raise ValueError(
                            "UnitTrained cannot select or reorder SNPs by ID because training "
                            f"SNP IDs repeat (for example, {repeated[0]!r}); use the training order")
                    self.sid_to_index = sid_to_index
                index = [self.sid_to_index[sid] for sid in snps.sid]
                if hasattr(self.stats, "shape"):
                    # Index in the stats' own module, so CuPy stats stay on the GPU.
                    stats_xp = pstutil.get_array_module(self.stats)
                    stats = self.stats[stats_xp.asarray(index, dtype=np.intp)]
                else:  # for example, a nested list
                    stats = np.array([self.stats[i] for i in index])
        else:
            warnings.warn(
                "standardizing an nparray instead of a SnpData is deprecated",
                DeprecationWarning,
            )  # LATER test coverage
            val = snps
            stats = self.stats

        # _standardize_unit_and_beta validates the deviations after converting stats to
        # the SNP device and dtype, before changing values.
        self._standardize_unit_and_beta(
            val,
            is_beta=False,
            a=np.nan,
            b=np.nan,
            apply_in_place=True,
            use_stats=True,
            stats=stats,
            num_threads=num_threads,
            force_python_only=force_python_only,
        )

        if return_trained:
            return snps, self
        else:
            return snps


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)

    import doctest

    doctest.testmod(optionflags=doctest.ELLIPSIS | doctest.NORMALIZE_WHITESPACE)
