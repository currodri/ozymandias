"""Thread pool shared by all readers. File reads and array copies release the GIL."""

import os
from concurrent.futures import ThreadPoolExecutor


def num_threads(requested=None):
    if requested is None:
        requested = os.environ.get("OZY_NUM_THREADS")
    if requested is None:
        try:
            available = len(os.sched_getaffinity(0))
        except AttributeError:
            available = os.cpu_count() or 1
        return min(available, 16)
    count = int(requested)
    if count < 1:
        raise ValueError("the number of threads must be at least 1")
    return count


def thread_map(function, items, threads=None):
    """``list(map(function, items))`` on several threads, in order."""
    items = list(items)
    count = min(num_threads(threads), len(items))
    if count <= 1:
        return [function(i) for i in items]
    with ThreadPoolExecutor(count) as pool:
        return list(pool.map(function, items))
