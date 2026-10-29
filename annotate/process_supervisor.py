#!/usr/bin/env python3
"""Run a noninteractive shell driver with bounded process-group cancellation."""

from __future__ import annotations

import argparse
import os
from pathlib import Path
import signal
import subprocess
import sys


DRIVER_ENV = "_BIO_TOOLS_SUPERVISED_DRIVER"
GROUP_ENV = "_BIO_TOOLS_SUPERVISED_GROUP"
STOP_SIGNALS = (signal.SIGINT, signal.SIGTERM, signal.SIGHUP)


class ProcessInterrupted(Exception):
    def __init__(self, signum):
        self.signum = signum
        super().__init__(f"signal {signum}")


def signal_group(proc, signum):
    try:
        os.killpg(proc.pid, signum)
    except ProcessLookupError:
        pass


def stop_process_group(proc, signum=signal.SIGTERM, grace_seconds=5):
    """Stop a group under run_process_group's non-raising signal recorder."""
    signal_group(proc, signum)
    try:
        proc.wait(timeout=grace_seconds)
    except subprocess.TimeoutExpired:
        pass
    # A shell can exit before its tools. Leader exit is not group completion.
    signal_group(proc, signal.SIGKILL)
    proc.wait()


def run_process_group(argv, *, grace_seconds=5, **popen_options):
    """Main-thread runner: defer stop exceptions until the owned group is stopped."""
    pending = None

    def interrupted(signum, _frame):
        nonlocal pending
        if pending is None:
            pending = signum

    previous = {sig: signal.signal(sig, interrupted) for sig in STOP_SIGNALS}
    proc = None
    try:
        # Recording rather than raising in the handler closes the Popen startup
        # race: once the child exists we can always stop its complete group.
        if pending is None:
            proc = subprocess.Popen(argv, start_new_session=True, **popen_options)
            while pending is None:
                try:
                    code = proc.wait(timeout=0.1)
                    break
                except subprocess.TimeoutExpired:
                    pass
        if pending is not None:
            if proc is not None:
                stop_process_group(proc, pending, grace_seconds)
            raise ProcessInterrupted(pending)
        # Even a successful driver must not leave background tools running.
        stop_process_group(proc, grace_seconds=grace_seconds)
        if pending is not None:
            raise ProcessInterrupted(pending)
        return code
    finally:
        if proc is not None and proc.poll() is None:
            stop_process_group(proc, grace_seconds=grace_seconds)
        for sig, handler in previous.items():
            signal.signal(sig, handler)


def supervise(driver, arguments, grace_seconds=5):
    worker_env = {**os.environ, DRIVER_ENV: str(driver)}
    worker_env.pop(GROUP_ENV, None)
    try:
        code = run_process_group(["sh", str(driver), *arguments],
                                 grace_seconds=grace_seconds, env=worker_env)
        return 128 - code if code < 0 else code
    except ProcessInterrupted as exc:
        print(f"ERROR: driver interrupted by signal {exc.signum}", file=sys.stderr)
        return 128 + exc.signum


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("driver", type=Path)
    parser.add_argument("arguments", nargs=argparse.REMAINDER)
    args = parser.parse_args()
    driver = args.driver.absolute()
    if not driver.is_file():
        parser.error(f"shell driver not found: {driver}")
    try:
        if os.environ.get(GROUP_ENV) == str(os.getpgrp()):
            # A nested driver stays in the owning supervisor's group. Creating
            # another session here would let it escape the outer cancellation.
            os.execvpe("sh", ["sh", str(driver), *args.arguments],
                       {**os.environ, DRIVER_ENV: str(driver)})
        return supervise(driver, args.arguments)
    except OSError as exc:
        print(f"ERROR: cannot run shell driver: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
