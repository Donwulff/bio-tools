#!/usr/bin/env python3
"""Synthetic process supervision tests; no datasets, Java or network required."""

import json
from contextlib import redirect_stderr
import io
import os
from pathlib import Path
import signal
import subprocess
import sys
import tempfile
import time
import unittest
from unittest.mock import patch

import process_supervisor as supervisor


HERE = Path(__file__).resolve().parent
SLEEP_TREE = r'''
import json, os, signal, subprocess, sys, time
from pathlib import Path
ignore = os.environ.get("TEST_IGNORE") == "1"
if ignore:
    for sig in (signal.SIGINT, signal.SIGTERM, signal.SIGHUP):
        signal.signal(sig, signal.SIG_IGN)
if os.environ.get("TEST_SIGNAL_LOG"):
    def received(signum, _frame):
        Path(os.environ["TEST_SIGNAL_LOG"]).write_text(str(signum))
        sys.exit(0)
    for sig in (signal.SIGINT, signal.SIGTERM, signal.SIGHUP):
        signal.signal(sig, received)
child = subprocess.Popen([sys.executable, "-c", "import time; time.sleep(60)"])
ready = Path(os.environ["TEST_READY"])
temp = ready.with_suffix(".tmp")
temp.write_text(json.dumps({"pids": [os.getpid(), child.pid], "group": os.getpgrp()}))
temp.replace(ready)
if "TEST_EXIT" in os.environ:
    sys.exit(int(os.environ["TEST_EXIT"]))
time.sleep(60)
'''


def alive(pid):
    stat = Path(f"/proc/{pid}/stat")
    try:
        # A dead grandchild can wait on init's reaper; it is not still running.
        return stat.read_text().rsplit(")", 1)[1].split()[0] != "Z"
    except FileNotFoundError:
        return False


class SupervisorTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory(prefix="supervisor-test-")
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        self.ready = self.root / "ready.json"
        self.worker = self.root / "worker with spaces.py"
        self.worker.write_text(SLEEP_TREE)
        self.driver = self.root / "driver with spaces.sh"
        self.driver.write_text('exec "$TEST_PYTHON" "$TEST_WORKER"\n')
        self.env = {k: v for k, v in os.environ.items()
                    if k not in (supervisor.DRIVER_ENV, supervisor.GROUP_ENV)}
        self.env.update(TEST_READY=str(self.ready), TEST_PYTHON=sys.executable,
                        TEST_WORKER=str(self.worker))

    def start(self, extra_env=None, session=False):
        proc = subprocess.Popen([sys.executable, str(HERE / "process_supervisor.py"),
                                 str(self.driver)], env={**self.env, **(extra_env or {})},
                                cwd=self.root, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                                text=True, start_new_session=session)
        def cleanup():
            if proc.poll() is None:
                proc.kill()
            group = getattr(proc, "test_group", None)
            if group is not None:
                if group != os.getpgrp():
                    try:
                        os.killpg(group, signal.SIGKILL)
                    except ProcessLookupError:
                        pass
            proc.communicate(timeout=5)
        self.addCleanup(cleanup)
        return proc

    def tree(self, proc):
        deadline = time.monotonic() + 8
        while not self.ready.exists() and time.monotonic() < deadline and proc.poll() is None:
            time.sleep(0.02)
        self.assertTrue(self.ready.exists(), "synthetic tool never started")
        tree = json.loads(self.ready.read_text())
        proc.test_group = tree["group"]
        self.assertNotEqual(tree["group"], os.getpgrp())
        return tree

    def assert_stopped(self, tree):
        deadline = time.monotonic() + 2
        while any(alive(pid) for pid in tree["pids"]) and time.monotonic() < deadline:
            time.sleep(0.02)
        self.assertFalse(any(alive(pid) for pid in tree["pids"]), tree)

    def test_pid_signals_stop_the_entire_group(self):
        for signum in supervisor.STOP_SIGNALS:
            with self.subTest(signal=signum):
                self.ready.unlink(missing_ok=True)
                proc = self.start()
                tree = self.tree(proc)
                proc.send_signal(signum)
                out, err = proc.communicate(timeout=8)
                self.assertEqual(proc.returncode, 128 + signum, out + err)
                self.assert_stopped(tree)

    def test_terminal_style_signal_to_outer_group(self):
        proc = self.start(session=True)
        tree = self.tree(proc)
        os.killpg(proc.pid, signal.SIGINT)
        proc.communicate(timeout=8)
        self.assertEqual(proc.returncode, 130)
        self.assert_stopped(tree)

    def test_worker_receives_the_original_signal(self):
        for signum in supervisor.STOP_SIGNALS:
            with self.subTest(signal=signum):
                self.ready.unlink(missing_ok=True)
                log = self.root / f"received-{signum}"
                proc = self.start({"TEST_SIGNAL_LOG": str(log)})
                tree = self.tree(proc)
                proc.send_signal(signum)
                proc.communicate(timeout=8)
                self.assertEqual(proc.returncode, 128 + signum)
                self.assertEqual(log.read_text(), str(signum))
                self.assert_stopped(tree)

    def test_pipeline_is_stopped_without_signalling_unrelated_processes(self):
        self.driver.write_text('"$TEST_PYTHON" "$TEST_WORKER" | cat\n')
        unrelated = subprocess.Popen([sys.executable, "-c", "import time; time.sleep(60)"],
                                     start_new_session=True)
        def cleanup_unrelated():
            unrelated.kill()
            unrelated.wait()
        self.addCleanup(cleanup_unrelated)
        proc = self.start()
        tree = self.tree(proc)
        proc.terminate()
        proc.communicate(timeout=8)
        self.assertEqual(proc.returncode, 143)
        self.assert_stopped(tree)
        self.assertIsNone(unrelated.poll())

    def test_signal_ignoring_tools_are_killed_after_bounded_wait(self):
        proc = self.start({"TEST_IGNORE": "1"})
        tree = self.tree(proc)
        start = time.monotonic()
        proc.terminate()
        proc.communicate(timeout=8)
        self.assertEqual(proc.returncode, 143)
        self.assertGreaterEqual(time.monotonic() - start, 4)
        self.assert_stopped(tree)

    def test_repeated_signals_cannot_interrupt_cleanup(self):
        proc = self.start({"TEST_IGNORE": "1"})
        tree = self.tree(proc)
        proc.terminate()
        time.sleep(0.1)
        proc.send_signal(signal.SIGINT)
        proc.send_signal(signal.SIGHUP)
        proc.communicate(timeout=8)
        self.assertEqual(proc.returncode, 143)
        self.assert_stopped(tree)

    def test_success_and_failure_both_clean_background_children(self):
        for code in (0, 23):
            with self.subTest(code=code):
                self.ready.unlink(missing_ok=True)
                proc = self.start({"TEST_EXIT": str(code), "TEST_IGNORE": "1"})
                tree = self.tree(proc)
                proc.communicate(timeout=8)
                self.assertEqual(proc.returncode, code)
                self.assert_stopped(tree)

    def test_streams_arguments_environment_and_cwd_are_preserved(self):
        self.driver.write_text('printf "%s\\n" "$PWD" "$1" "$2" "$TEST_VALUE"\n'
                               'cat\nprintf "synthetic stderr\\n" >&2\nexit 23\n')
        value = 'literal$(touch BAD)* with spaces'
        proc = subprocess.run([sys.executable, str(HERE / "process_supervisor.py"),
                               str(self.driver), value, "--flag"],
                              input="stdin data\n", env={**self.env, "TEST_VALUE": value},
                              cwd=self.root, capture_output=True, text=True, timeout=8)
        self.assertEqual(proc.returncode, 23, proc.stderr)
        self.assertEqual(proc.stdout, f"{self.root}\n{value}\n--flag\n{value}\nstdin data\n")
        self.assertEqual(proc.stderr, "synthetic stderr\n")
        self.assertFalse((self.root / "BAD").exists())

    def test_signal_terminated_worker_has_shell_style_status(self):
        self.driver.write_text('kill -TERM "$$"\n')
        proc = self.start()
        proc.communicate(timeout=8)
        self.assertEqual(proc.returncode, 143)

    def test_missing_driver_fails_without_starting_a_tool(self):
        self.driver.unlink()
        proc = self.start()
        _, err = proc.communicate(timeout=8)
        self.assertEqual(proc.returncode, 2)
        self.assertIn("shell driver not found", err)
        self.assertFalse(self.ready.exists())

    def test_startup_signal_cannot_orphan_a_just_created_child(self):
        class FakeProcess:
            returncode = None
            pid = 123
            def poll(self):
                return self.returncode
            def wait(self, timeout=None):
                self.returncode = -signal.SIGTERM
                return self.returncode
        proc = FakeProcess()
        def spawn(*_args, **_kwargs):
            signal.getsignal(signal.SIGTERM)(signal.SIGTERM, None)
            return proc
        original = {sig: signal.getsignal(sig) for sig in supervisor.STOP_SIGNALS}
        with patch.object(supervisor.subprocess, "Popen", side_effect=spawn), \
             patch.object(supervisor.os, "killpg") as kill, redirect_stderr(io.StringIO()):
            self.assertEqual(supervisor.supervise(self.driver, []), 143)
        self.assertEqual(kill.call_args_list[0].args, (123, signal.SIGTERM))
        self.assertEqual(kill.call_args_list[-1].args, (123, signal.SIGKILL))
        self.assertEqual({sig: signal.getsignal(sig) for sig in original}, original)

    def test_missing_group_during_cleanup_is_harmless(self):
        proc = unittest.mock.Mock(pid=123)
        with patch.object(supervisor.os, "killpg", side_effect=ProcessLookupError):
            supervisor.stop_process_group(proc)
        self.assertEqual(proc.wait.call_count, 2)

    def test_first_cancellation_during_normal_cleanup_is_not_lost(self):
        proc = unittest.mock.Mock(pid=123, returncode=0)
        proc.wait.return_value = 0
        proc.poll.return_value = 0
        def stop_group(_pid, _signum):
            signal.getsignal(signal.SIGTERM)(signal.SIGTERM, None)
        with patch.object(supervisor.subprocess, "Popen", return_value=proc), \
             patch.object(supervisor.os, "killpg", side_effect=stop_group), \
             redirect_stderr(io.StringIO()):
            self.assertEqual(supervisor.supervise(self.driver, []), 143)

    def test_nested_driver_stays_in_the_owning_group(self):
        nested = self.root / "nested.sh"
        nested.write_text(f'SCRIPT_DIR="{HERE}"\n. "$SCRIPT_DIR/lib_liftover.sh"\n'
                          'supervise_liftover_driver "$@"\n'
                          'exec "$TEST_PYTHON" "$TEST_WORKER"\n')
        self.driver.write_text(f'SCRIPT_DIR="{HERE}"\n. "$SCRIPT_DIR/lib_liftover.sh"\n'
                               'supervise_liftover_driver "$@"\n'
                               'printf "%s" "$$" > "$TEST_OUTER_PID"\n'
                               'sh "$TEST_NESTED"\n')
        outer = self.root / "outer.pid"
        proc = self.start({"TEST_NESTED": str(nested), "TEST_OUTER_PID": str(outer),
                           supervisor.GROUP_ENV: "not-a-current-group"})
        tree = self.tree(proc)
        self.assertEqual(tree["group"], int(outer.read_text()))
        proc.terminate()
        proc.communicate(timeout=8)
        self.assertEqual(proc.returncode, 143)
        self.assert_stopped(tree)


if __name__ == "__main__":
    unittest.main()
