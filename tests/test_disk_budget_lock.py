"""The ledger lock of scripts/disk_budget.py: an owner removes only its own lock, one of several waiters
breaks a stale lock, a live owner is never broken however long it holds, a stalled filesystem does not make
a live lock look stale, filesystem errors are retried instead of raised, and only ledger work runs under
the lock. Time constants are shortened (STALE_LOCK 1 s)."""

import argparse
import errno
import importlib.util
import io
import os
import tempfile
import threading
import time
import unittest
from pathlib import Path
from unittest import mock

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("disk_budget", ROOT / "scripts" / "disk_budget.py")
db = importlib.util.module_from_spec(spec)
spec.loader.exec_module(db)

FAST = {"STALE_LOCK": 1.0, "HEARTBEAT": 0.1, "SLOW_POLL": 0.5, "RETRY": 0.05, "LOCK_POLL": 0.05}


def reserve_args(ledger, chunk="c", nbytes=10, failed_dir=None):
    return argparse.Namespace(ledger=str(ledger), chunk=chunk, bytes=nbytes, budget=100, kept_cap=None,
                              failed_dir=failed_dir, poll=1)


class TestLedgerLock(unittest.TestCase):
    def setUp(self):
        self.patches = [mock.patch.object(db, name, value) for name, value in FAST.items()]
        self.err = io.StringIO()
        self.patches.append(mock.patch.object(db.sys, "stderr", self.err))
        for p in self.patches:
            p.start()
        self.tmp = tempfile.TemporaryDirectory()
        self.ledger = Path(self.tmp.name)
        self.lock = self.ledger / "lock"

    def tearDown(self):
        for p in self.patches:
            p.stop()
        self.tmp.cleanup()

    def test_an_owner_never_removes_a_lock_it_no_longer_holds(self):
        with db.ledger_lock(self.ledger):
            owner = db.lock_state(self.lock)[0]
            os.rmdir(self.lock / owner)  # a waiter broke it ...
            db.remove_lock(self.lock)
            os.mkdir(self.lock)  # ... and another process took it
            os.mkdir(self.lock / "other.1.x")
        self.assertEqual(db.lock_state(self.lock)[0], "other.1.x")
        self.assertIn("no longer this process's", self.err.getvalue())

    def test_of_several_waiters_one_breaks_a_stale_lock_and_each_then_holds_it_alone(self):
        os.mkdir(self.lock)
        os.mkdir(self.lock / "deadhost.1.dead")
        (self.lock / "beat").write_text("7")
        inside, most, done = [0], [0], []
        guard, barrier = threading.Lock(), threading.Barrier(4)

        def worker(i):
            barrier.wait()
            with db.ledger_lock(self.ledger):
                with guard:
                    inside[0] += 1
                    most[0] = max(most[0], inside[0])
                time.sleep(0.05)
                with guard:
                    inside[0] -= 1
                done.append(i)

        threads = [threading.Thread(target=worker, args=(i,)) for i in range(4)]
        for t in threads:
            t.start()
        for t in threads:
            t.join(30)
        self.assertEqual(sorted(done), [0, 1, 2, 3])
        self.assertEqual(most[0], 1)
        self.assertEqual(self.err.getvalue().count("broke a lock"), 1)
        self.assertFalse(self.lock.exists())

    def test_a_live_owner_is_never_broken_however_long_it_holds(self):
        held, release, got = threading.Event(), threading.Event(), []

        def owner():
            with db.ledger_lock(self.ledger):
                held.set()
                release.wait(20)

        def waiter():
            with db.ledger_lock(self.ledger):
                got.append(time.monotonic())

        first = threading.Thread(target=owner)
        first.start()
        held.wait(5)
        second = threading.Thread(target=waiter)
        second.start()
        time.sleep(3 * FAST["STALE_LOCK"])
        self.assertEqual(got, [])  # still waiting after three times the stale limit
        released = time.monotonic()
        release.set()
        first.join(10)
        second.join(10)
        self.assertGreaterEqual(got[0], released)
        self.assertNotIn("broke a lock", self.err.getvalue())

    def test_a_stalled_filesystem_does_not_make_a_live_lock_look_stale(self):
        """Owner and waiter both stall for three times the stale limit (the owner cannot beat, the waiter's
        look at the lock hangs); when the filesystem answers again the waiter must not break the lock."""
        stalled = threading.Event()
        state, write = db.lock_state, Path.write_text

        def slow_state(path):
            while stalled.is_set():
                time.sleep(0.01)
            return state(path)

        def slow_write(self, *args, **kwargs):
            while stalled.is_set():
                time.sleep(0.01)
            return write(self, *args, **kwargs)

        held, release, got = threading.Event(), threading.Event(), []

        def owner():
            with db.ledger_lock(self.ledger):
                held.set()
                release.wait(20)

        def waiter():
            with db.ledger_lock(self.ledger):
                got.append(time.monotonic())

        with mock.patch.object(db, "lock_state", slow_state), mock.patch.object(Path, "write_text", slow_write):
            first = threading.Thread(target=owner)
            first.start()
            held.wait(5)
            second = threading.Thread(target=waiter)
            second.start()
            time.sleep(0.3)
            stalled.set()
            time.sleep(3 * FAST["STALE_LOCK"])
            stalled.clear()
            time.sleep(0.5)
            self.assertEqual(got, [])
            released = time.monotonic()
            release.set()
            first.join(10)
            second.join(10)
        self.assertGreaterEqual(got[0], released)
        self.assertNotIn("broke a lock", self.err.getvalue())

    def test_lock_and_ledger_operations_retry_instead_of_raising(self):
        (self.ledger / "kept").mkdir()
        (self.ledger / "kept" / "old").write_text("5")
        mkdir, rmdir, read = os.mkdir, os.rmdir, Path.read_text
        fails = {"mkdir": 2, "rmdir": 1, "read": 1}

        def flaky(kind, real):
            def call(*args, **kwargs):
                if fails[kind]:
                    fails[kind] -= 1
                    raise OSError(errno.EIO, "Input/output error")
                return real(*args, **kwargs)
            return call

        with mock.patch.object(db.os, "mkdir", flaky("mkdir", mkdir)), mock.patch.object(db.os, "rmdir", flaky("rmdir", rmdir)), \
                mock.patch.object(Path, "read_text", flaky("read", read)):
            code = db.reserve(reserve_args(self.ledger))
        self.assertEqual(code, 0)
        self.assertEqual((self.ledger / "reserved" / "c").read_text(), "10")
        self.assertEqual(fails, {"mkdir": 0, "rmdir": 0, "read": 0})
        self.assertFalse(self.lock.exists())

    def test_the_failed_folder_is_walked_before_the_lock_is_taken(self):
        locked_during_walk = []
        walk = db.folder_bytes

        def watched(path):
            locked_during_walk.append(self.lock.exists())
            return walk(path)

        (self.ledger / "failed").mkdir()
        with mock.patch.object(db, "folder_bytes", watched):
            self.assertEqual(db.reserve(reserve_args(self.ledger, failed_dir=str(self.ledger / "failed"))), 0)
        self.assertEqual(locked_during_walk, [False])

    def test_an_empty_lock_left_by_an_older_version_is_taken_as_stale(self):
        os.mkdir(self.lock)
        self.assertEqual(db.reserve(reserve_args(self.ledger)), 0)
        self.assertIn("never wrote its token", self.err.getvalue())


if __name__ == "__main__":
    unittest.main()
