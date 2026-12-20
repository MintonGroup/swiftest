import os
import subprocess
import sys
from pathlib import Path


def _binary_dir() -> Path:
    # Prefer the directory containing the compiled extension (same directory in wheel installs,
    # and the active environment's installed binaries in editable installs).
    try:
        from swiftest import core as _core
    except ImportError:
        return Path(__file__).resolve().parent
    return Path(_core.__file__).resolve().parent


def _resolve_binary_path(binary_name: str) -> Path:
    """
    The path of a Swiftest executable.

    If an x86-64-v3 copy of it was built (``<binary_name>_x86_64_v3``) and this CPU runs it, that copy is returned
    instead; see :mod:`swiftest._cpu`.
    """
    from ._cpu import V3_SUFFIX, cpu_target

    ext = ".exe" if os.name == "nt" else ""
    stem = binary_name.removesuffix(".exe")
    candidates = [_binary_dir()]
    if candidates[0] != Path(__file__).resolve().parent:
        candidates.append(Path(__file__).resolve().parent)
    names = [f"{stem}{ext}"]
    if cpu_target() == "x86-64-v3":
        names.insert(0, f"{stem}{V3_SUFFIX}{ext}")
    for directory in candidates:
        for name in names:
            if (directory / name).is_file():
                return directory / name
    return candidates[-1] / names[-1]


def main_caf():
    binary_path = _resolve_binary_path("swiftest_caf")
    if binary_path.is_file():
        main("swiftest_caf")
    else:
        print(
            "This version of swiftest has not been compiled with coarray support. The standard version of swiftest will be executed instead."
        )
        main()
    return


def main(binary_name="swiftest"):
    """
    Executes the 'swiftest' binary located in the package root, passing along any command-line arguments, and streams the output to the terminal in real-time, handling progress bars correctly by using a pseudo-terminal.

    Parameters
    ----------
    binary_name : str, optional
        The name of the binary to execute. Default is 'swiftest'.
    """
    binary_path = _resolve_binary_path(binary_name)
    args = [str(binary_path), *sys.argv[1:]]

    if os.name == "nt":
        from ._solver import environment

        env = environment(binary_path)

        if not sys.stdout.isatty():
            res = subprocess.run(args, env=env)
            if res.returncode != 0:
                sys.exit(res.returncode)
            return

        import threading

        from winpty import PtyProcess

        proc = PtyProcess.spawn(args, env=env)

        def read_output():
            while proc.isalive():
                try:
                    data = proc.read()
                except EOFError:
                    break
                if not data:
                    break
                sys.stdout.write(data)
                sys.stdout.flush()

        t = threading.Thread(target=read_output)
        t.start()

        proc.wait()
        t.join()
        if proc.exitstatus:
            sys.exit(proc.exitstatus)
    else:
        # Output that goes to a file (a batch job's log, say) is passed straight through: a pseudo-terminal would turn
        # every line end into CR LF
        if not sys.stdout.isatty():
            res = subprocess.run(args)
            if res.returncode != 0:
                sys.exit(res.returncode)
            return

        import pty
        import select

        pid, fd = pty.fork()
        if pid == 0:
            try:
                os.execv(str(binary_path), args)
            finally:
                os._exit(127)  # execv failed: never let the child run the parent's Python code
        else:
            try:
                while True:
                    r, _, _ = select.select([fd], [], [])
                    if fd in r:
                        output = os.read(fd, 1024)
                        if not output:
                            break
                        sys.stdout.buffer.write(output)
                        sys.stdout.flush()
            except OSError:
                pass
            _, status = os.waitpid(pid, 0)
            sys.exit(_exit_code(status))


def _exit_code(status: int) -> int:
    """Exit code for a child's wait status: its own exit code, or 128 + the signal that killed it (shell convention)."""
    if os.WIFSIGNALED(status):
        return 128 + os.WTERMSIG(status)
    return os.WEXITSTATUS(status) if os.WIFEXITED(status) else 1


if __name__ == "__main__":
    main()
