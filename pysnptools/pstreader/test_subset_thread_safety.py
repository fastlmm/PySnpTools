import concurrent.futures
import multiprocessing
import os
import pickle
import tempfile
import threading
import unittest

import cloudpickle
import numpy as np

from pysnptools.pstreader import _subset as subset_module
from pysnptools.snpreader import Bed, SnpData, SnpReader


class _BlockingSnpReader(SnpReader):
    """Test reader that pauses deterministically during the first .row access."""

    def __init__(self, inner, entered_event, release_event):
        super(_BlockingSnpReader, self).__init__()
        self._inner = inner
        self._entered = entered_event
        self._release = release_event
        self._lock = threading.Lock()
        self.row_calls = 0
        self.col_calls = 0

    @property
    def row(self):
        with self._lock:
            self.row_calls += 1
            first = self.row_calls == 1
        if first:
            self._entered.set()
            assert self._release.wait(timeout=5.0), "timed out waiting to release row"
        return self._inner.row

    @property
    def col(self):
        with self._lock:
            self.col_calls += 1
        return self._inner.col

    @property
    def col_property(self):
        return self._inner.col_property

    def _read(
        self,
        row_index_or_none,
        col_index_or_none,
        order,
        dtype,
        force_python_only,
        view_ok,
        num_threads,
    ):
        return self._inner._read(
            row_index_or_none,
            col_index_or_none,
            order,
            dtype,
            force_python_only,
            view_ok,
            num_threads,
        )


class _FlakyColSnpReader(SnpReader):
    """Test reader whose .col fails once, then succeeds."""

    def __init__(self, inner):
        super(_FlakyColSnpReader, self).__init__()
        self._inner = inner
        self.col_calls = 0

    @property
    def row(self):
        return self._inner.row

    @property
    def col(self):
        self.col_calls += 1
        if self.col_calls == 1:
            raise RuntimeError("transient col failure")
        return self._inner.col

    @property
    def col_property(self):
        return self._inner.col_property

    def _read(
        self,
        row_index_or_none,
        col_index_or_none,
        order,
        dtype,
        force_python_only,
        view_ok,
        num_threads,
    ):
        return self._inner._read(
            row_index_or_none,
            col_index_or_none,
            order,
            dtype,
            force_python_only,
            view_ok,
            num_threads,
        )


def _make_snpdata(n_rows=6, n_cols=4, seed=0):
    rng = np.random.default_rng(seed)
    iid = np.array([["fam", f"id{i}"] for i in range(n_rows)])
    sid = np.array([f"s{j}" for j in range(n_cols)])
    pos = np.array([[1, j * 0.1, (j + 1) * 100] for j in range(n_cols)], dtype=float)
    val = rng.integers(0, 3, size=(n_rows, n_cols)).astype(float)
    return SnpData(iid=iid, sid=sid, pos=pos, val=val, xp=np)


def _spawn_subset_worker(subset):
    return subset.col_property.shape, subset.read().val.shape


class TestSubsetThreadSafety(unittest.TestCase):
    def test_snp_subset_concurrent_init_deterministic(self):
        """Deterministically reproduces the 1.1.0 _SnpSubset._col_property race."""
        base = _make_snpdata()
        entered = threading.Event()
        release = threading.Event()
        blocking = _BlockingSnpReader(base, entered, release)
        subset = blocking[:4, :3]

        errors = []
        results = {}

        def worker(name):
            try:
                results[name] = (
                    subset.col_property.copy(),
                    subset.row.copy(),
                    subset.col.copy(),
                )
            except BaseException as exc:
                errors.append((name, exc))

        t1 = threading.Thread(target=worker, args=("t1",))
        t1.start()
        self.assertTrue(entered.wait(timeout=5.0))

        t2 = threading.Thread(target=worker, args=("t2",))
        t2.start()
        t2.join(timeout=0.05)

        release.set()
        t1.join(timeout=5.0)
        t2.join(timeout=5.0)
        self.assertFalse(t1.is_alive())
        self.assertFalse(t2.is_alive())

        if errors:
            raise errors[0][1]

        expected = base[:4, :3]
        for name in ("t1", "t2"):
            col_prop, row, col = results[name]
            np.testing.assert_array_equal(col_prop, expected.col_property)
            np.testing.assert_array_equal(row, expected.row)
            np.testing.assert_array_equal(col, expected.col)

        self.assertEqual(blocking.col_calls, 1)
        np.testing.assert_array_equal(subset.read().val, expected.read().val)

    def test_snp_subset_exception_safety(self):
        """A failed _run_once() must not leave _ran_once=True and cause AttributeError."""
        base = _make_snpdata()
        flaky = _FlakyColSnpReader(base)
        subset = flaky[:3, :2]

        with self.assertRaisesRegex(RuntimeError, "transient col failure"):
            _ = subset.col_property

        np.testing.assert_array_equal(subset.col_property, base[:3, :2].col_property)
        np.testing.assert_array_equal(subset.row, base[:3, :2].row)
        self.assertEqual(flaky.col_calls, 2)

    def test_nested_subset_reentrancy_and_pickling(self):
        """Nested subsets, pickle, and cloudpickle work before and after _run_once()."""
        base = _make_snpdata()
        outer = base[:5, :3][:3, :2]

        for dumps, loads in (
            (pickle.dumps, pickle.loads),
            (cloudpickle.dumps, cloudpickle.loads),
        ):
            restored = loads(dumps(outer))
            np.testing.assert_array_equal(
                restored.col_property, base[:3, :2].col_property
            )
            np.testing.assert_array_equal(restored.read().val, base[:3, :2].read().val)

        _ = outer.col_property
        for dumps, loads in (
            (pickle.dumps, pickle.loads),
            (cloudpickle.dumps, cloudpickle.loads),
        ):
            restored = loads(dumps(outer))
            np.testing.assert_array_equal(
                restored.col_property, base[:3, :2].col_property
            )
            np.testing.assert_array_equal(restored.read().val, base[:3, :2].read().val)

    def test_unrelated_file_backed_subsets_concurrent_init(self):
        """Concurrent initialization of unrelated Bed-backed subsets succeeds."""
        base = _make_snpdata(n_rows=8, n_cols=6)
        with tempfile.TemporaryDirectory() as tmpdir:
            paths = []
            for idx in range(4):
                path = os.path.join(tmpdir, f"sample_{idx}.bed")
                Bed.write(path, base, count_A1=True)
                paths.append(path)

            subsets = [Bed(p, count_A1=True)[:5, :4] for p in paths]
            barrier = threading.Barrier(len(subsets))

            def init_subset(sub):
                barrier.wait(timeout=5.0)
                return sub.col_property.shape, sub.read().val.shape

            with concurrent.futures.ThreadPoolExecutor(max_workers=len(subsets)) as ex:
                shapes = list(ex.map(init_subset, subsets))
            self.assertEqual(shapes, [((4, 3), (5, 4))] * len(subsets))

    def test_multiprocessing_spawn_and_fork(self):
        """Subsets work under spawn and do not deadlock after POSIX fork."""
        base = _make_snpdata()
        subset = base[:4, :3]

        # Spawn compatibility (pickled uninitialized subset)
        spawn_ctx = multiprocessing.get_context("spawn")
        with spawn_ctx.Pool(1) as pool:
            self.assertEqual(
                pool.apply(_spawn_subset_worker, (subset,)), ((3, 3), (4, 3))
            )

        # POSIX fork compatibility when another thread holds _SUBSET_INIT_LOCK
        if not hasattr(os, "fork"):
            return

        held = threading.Event()
        release = threading.Event()

        def hold_lock():
            with subset_module._SUBSET_INIT_LOCK:
                held.set()
                release.wait(timeout=5.0)

        holder = threading.Thread(target=hold_lock)
        holder.start()
        self.assertTrue(held.wait(timeout=5.0))
        try:
            fork_ctx = multiprocessing.get_context("fork")
            q = fork_ctx.Queue()

            def child_fn():
                q.put(subset.col_property.shape)

            proc = fork_ctx.Process(target=child_fn)
            proc.start()
            proc.join(timeout=10.0)
            self.assertFalse(proc.is_alive(), "child deadlocked after fork")
            self.assertEqual(proc.exitcode, 0)
            self.assertEqual(q.get(timeout=2.0), (3, 3))
        finally:
            release.set()
            holder.join(timeout=5.0)


if __name__ == "__main__":
    unittest.main()
