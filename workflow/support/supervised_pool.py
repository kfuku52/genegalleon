"""Spawn workers that cannot keep a failed batch job's output pipe open."""
import os
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import get_context, parent_process
from threading import Thread


def _initialise(initializer, arguments):
    # The spawn sentinel also signals if the parent died before this initializer.
    # A daemon waiter does not block graceful ProcessPoolExecutor.shutdown().
    parent = parent_process()

    def watch_parent():
        parent.join()
        # The pool owner is gone. Do not flush inherited streams or attempt
        # multiprocessing cleanup through its (possibly broken) locks.
        os._exit(1)

    Thread(target=watch_parent, name="pool-parent-watch", daemon=True).start()
    if initializer is not None:
        initializer(*arguments)


def supervised_pool(*, max_workers, initializer=None, initargs=()):
    return ProcessPoolExecutor(max_workers=max_workers, mp_context=get_context("spawn"),
                               initializer=_initialise, initargs=(initializer, initargs))
