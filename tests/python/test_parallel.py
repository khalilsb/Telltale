from concurrent.futures import ThreadPoolExecutor
import threading
import time

import pytest

from aeroflow import parallel


def test_workers_keep_to_the_reservation_when_shared(monkeypatch):
    monkeypatch.delenv("AERO_WORKERS", raising=False)
    monkeypatch.setattr(parallel.os, "cpu_count", lambda: 22)
    monkeypatch.delenv("AERO_SHARED", raising=False)
    assert parallel.workers(100) == 11 and parallel.workers(100, 16) == 16 and parallel.workers(3) == 3
    monkeypatch.setattr(parallel.os, "cpu_count", lambda: 4)
    assert parallel.workers(100) == 4      # never fewer than reserved
    monkeypatch.setattr(parallel.os, "cpu_count", lambda: 22)
    monkeypatch.setenv("AERO_SHARED", "1")
    assert parallel.workers(100) == 4 and parallel.workers(100, 8) == 8
    monkeypatch.setenv("AERO_WORKERS", "2")
    assert parallel.workers(100, 8) == 2 and parallel.workers(0) == 1


def test_run_all_starts_the_costliest_first_and_keeps_order():
    started, lock = [], threading.Lock()

    def work(job):
        with lock:
            started.append(job)
        time.sleep(.01)
        return 10*job

    with ThreadPoolExecutor(1) as pool:
        assert parallel.run_all(pool, work, [1, 3, 2], cost=lambda job: job) == [10, 30, 20]
    assert started == [3, 2, 1]


def test_run_all_raises_the_first_failure_in_order():
    def work(job):
        if job:
            raise ValueError(job)
        return job

    with ThreadPoolExecutor(2) as pool, pytest.raises(ValueError, match="1"):
        parallel.run_all(pool, work, [0, 1, 2], cost=lambda job: job)
