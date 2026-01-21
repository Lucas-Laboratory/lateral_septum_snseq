#!/usr/bin/env python3
"""
Helper to keep macOS awake while you run long multiVI pipeline steps.

This script wraps the `caffeinate` utility so the machine will not go to sleep
until the supplied command finishes (or until you interrupt the script).
On non-macOS platforms the script simply runs the command (if provided)
without attempting to block sleep.
"""

import argparse
import signal
import subprocess
import sys
import time
from typing import List


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Prevent macOS from sleeping while a command runs."
    )
    parser.add_argument(
        "command",
        nargs=argparse.REMAINDER,
        help=(
            "Command to execute while keeping the system awake. "
            "Pass `--` before the command when using python to avoid ambiguity."
        ),
    )
    return parser.parse_args()


def is_darwin() -> bool:
    return sys.platform == "darwin"


def launch_caffeinate() -> subprocess.Popen[str]:
    try:
        return subprocess.Popen(["caffeinate", "-dimsu"])
    except FileNotFoundError:
        raise SystemExit("`caffeinate` not found. This script requires macOS utilities.")


def run_command(command: List[str]) -> int:
    if not command:
        print("Sleep prevention active. Press Ctrl+C to exit.", flush=True)
        exit_requested = False

        def _handle_sigint(signum: int, frame) -> None:  # noqa: D401 - signal handler
            nonlocal exit_requested
            exit_requested = True

        previous_handler = signal.getsignal(signal.SIGINT)
        signal.signal(signal.SIGINT, _handle_sigint)
        try:
            while not exit_requested:
                time.sleep(1)
        finally:
            signal.signal(signal.SIGINT, previous_handler)
        return 0

    completed = subprocess.run(command)
    return completed.returncode


def main() -> int:
    args = parse_args()
    if not is_darwin():
        if args.command:
            print(
                "Non-macOS platform detected; running command without sleep prevention.",
                file=sys.stderr,
            )
            completed = subprocess.run(args.command)
            return completed.returncode
        print(
            "Non-macOS platform detected; sleep prevention unavailable. Exiting.",
            file=sys.stderr,
        )
        return 0
    caffeinate_proc = launch_caffeinate()
    try:
        return_code = run_command(args.command)
    finally:
        caffeinate_proc.terminate()
        try:
            caffeinate_proc.wait(timeout=5)
        except subprocess.TimeoutExpired:
            caffeinate_proc.kill()
    return return_code


if __name__ == "__main__":
    sys.exit(main())
