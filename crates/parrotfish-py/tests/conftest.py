"""Fixtures of several test files. Only the standard library and pytest: the release workflow runs
test_readme.py where nothing else is installed."""

import sys
import threading
import time
from collections.abc import Callable, Iterator

import pytest


@pytest.fixture
def releases_the_gil() -> Iterator[Callable[..., bool]]:
    """Whether a call lets another Python thread run before it returns.

    The interpreter's own thread switching is off meanwhile, so the other thread advances during
    the call only if the call gives up the GIL, however busy the machine. A call can be over before
    the other thread is scheduled: it is repeated until that happens, or for `seconds`.
    """
    interval = sys.getswitchinterval()

    def check(call: Callable[[], object], seconds: float = 30) -> bool:
        count = 0
        done = threading.Event()

        def spin() -> None:
            nonlocal count
            while not done.is_set():
                count += 1
                time.sleep(1e-4)  # gives the GIL back

        thread = threading.Thread(target=spin)
        thread.start()
        try:
            deadline = time.monotonic() + seconds
            before = count
            while count == before and time.monotonic() < deadline:
                call()
            return count > before
        finally:
            done.set()
            thread.join()

    sys.setswitchinterval(1000)
    yield check
    sys.setswitchinterval(interval)
