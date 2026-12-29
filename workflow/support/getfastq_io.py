"""Run one foreground getfastq command under a shared POSIX slot limit."""

import argparse
import errno
import fcntl
import os
import random
import re
import signal
import stat
import sys
import time
from contextlib import ExitStack
from pathlib import Path

from shared_namespace_lock import NamespaceLockError, _directory

POOL_NAME = f".genegalleon-getfastq-{os.getuid()}"
CONTAINER_POOL = "/gg_getfastq_io"


def report(message):
    if sys.stderr is not None:
        print(f"[getfastq I/O] {message}", file=sys.stderr, flush=True)


def pressure(path=Path("/proc/pressure/io")):
    try:
        lines = path.read_text().splitlines()
        some, = (line.split()[1:] for line in lines if line.startswith("some "))
        fields = dict(item.split("=", 1) for item in some)
        if len(fields) != len(some):
            return None
        raw = fields["avg10"]
        if re.fullmatch(r"[0-9]+(?:\.[0-9]+)?", raw) and float(raw) <= 100:
            return float(raw)
    except (OSError, KeyError, ValueError):
        pass
    return None


def container_pool(root):
    # pathlib preserves a leading //, which Linux treats as a single slash.
    return sys.platform == "linux" and "/" + str(root).lstrip("/") == CONTAINER_POOL


def check_mount(fd, root):
    # A bind mount can mask the host path. Inspect the mount of the actual
    # descriptor. Fail closed for known local-only network locking modes.
    if sys.platform != "linux":
        return
    mount_id = next((line.split()[1] for line in Path(f"/proc/self/fdinfo/{fd}").read_text().splitlines()
                     if line.startswith("mnt_id:")), None)
    for line in Path("/proc/self/mountinfo").read_text().splitlines():
        if line.split()[0] == mount_id:
            fields, filesystem = line.split(" - ", 1)
            if container_pool(root) and fields.split()[4] != CONTAINER_POOL:
                raise ValueError("missing /gg_getfastq_io container bind")
            options = set(fields.split()[5].split(",") + filesystem.split()[2].split(","))
            if options & {"nolock", "local_lock=all", "local_lock=posix", "localflock", "noflock", "nobrl"}:
                raise ValueError("choose a shared pool with distributed POSIX record locks")
            return
    raise ValueError("cannot identify getfastq I/O coordination mount")


def policy_info(fd, original=None):
    info = os.fstat(fd)
    if original is not None and not os.path.samestat(original, info):
        raise ValueError("getfastq I/O lock file replaced during creation")
    if (not stat.S_ISREG(info.st_mode) or info.st_uid != os.geteuid() or info.st_nlink != 1
            or info.st_size > 3):
        raise ValueError("unsafe getfastq I/O lock file")
    return info


def check_policy_mode(fd, created):
    info = policy_info(fd)
    # Inherited permissions can override the mode requested at creation.
    # Only the exclusive creator may correct them, before writing policy.
    if created and info.st_mode & 0o777 != 0o600:
        os.fchmod(fd, 0o600)
        info = policy_info(fd)
    if info.st_mode & 0o777 != 0o600:
        raise ValueError("expected mode 0600 on getfastq I/O lock file")


def open_pool(root):
    if (not root.is_absolute() or ".." in root.parts or (root.name != POOL_NAME and not container_pool(root))
            or root.is_symlink() or root.samefile("/")):
        raise ValueError("set --pool to the absolute directory printed by --prepare-pool")
    with ExitStack() as temporary:
        directory = os.open(root, os.O_RDONLY | os.O_DIRECTORY | os.O_NOFOLLOW)
        temporary.callback(os.close, directory)
        info = os.fstat(directory)
        if info.st_uid != os.geteuid() or info.st_mode & 0o777 != 0o700:
            raise ValueError(f"expected private user-owned getfastq I/O directory: {root}")
        # A private directory in a container layer cannot coordinate other
        # jobs. Check the actual mount before creating anything there.
        check_mount(directory, root)
        flags = os.O_RDWR | os.O_NOFOLLOW | os.O_NONBLOCK
        original = None
        try:
            fd = os.open("slots.v1", flags | os.O_CREAT | os.O_EXCL, 0o600, dir_fd=directory)
        except FileExistsError:
            created = False
            fd = os.open("slots.v1", flags, dir_fd=directory)
        else:
            created = True
            if sys.platform == "linux":
                # Docker Desktop's fakeowner can give the creator an invisible
                # mount ID. Reopen the same inode for validation and locking.
                temporary.callback(os.close, fd)
                original = policy_info(fd)
                if original.st_mode & 0o600 != 0o600:
                    # An inherited ACL can block O_RDWR. Verify the mount and
                    # inode before correcting permissions via the creator fd.
                    probe_flags = getattr(os, "O_PATH", os.O_RDONLY) | os.O_NOFOLLOW | os.O_NONBLOCK
                    probe = os.open("slots.v1", probe_flags, dir_fd=directory)
                    temporary.callback(os.close, probe)
                    check_mount(probe, root)
                    policy_info(probe, original)
                    check_policy_mode(fd, created=True)
                fd = os.open("slots.v1", flags, dir_fd=directory)
        try:
            if original is not None:
                policy_info(fd, original)
            temporary.close()  # Closing another fd for this inode would release POSIX locks.
            return fd, created
        except BaseException:
            os.close(fd)
            raise


def try_lock(fd, start, length=1):
    try:
        fcntl.lockf(fd, fcntl.LOCK_EX | fcntl.LOCK_NB, length, start)
        return True
    except OSError as exc:
        if exc.errno not in (errno.EACCES, errno.EAGAIN):
            raise
        return False


def try_slot(fd, slots, check_only=False):
    # Byte zero serializes policy changes. A new limit is legal only while
    # all slot bytes are idle. Never replace, truncate or unlink the inode.
    if not try_lock(fd, 0):
        return None
    try:
        policy = f"{slots:03d}".encode()
        current = os.pread(fd, 4, 0)
        if current and (len(current) != 3 or not current.isdigit() or current == b"000"):
            raise ValueError("unrecognized getfastq I/O policy file")
        # Preflight may probe whether an old limit is still in use, but
        # only command admission initializes or changes the policy.
        if current != policy:
            if not try_lock(fd, 1, 0):
                raise ValueError("--slots conflicts with active workers in this pool")
            if not check_only and os.pwrite(fd, policy, 0) != len(policy):
                raise OSError("failed to write getfastq I/O policy")
            fcntl.lockf(fd, fcntl.LOCK_UN, 0, 1)
        if check_only:
            return 0  # Policy checked, no worker slot reserved.
        for slot in range(1, slots + 1):
            if try_lock(fd, slot):
                return slot
        return None
    finally:
        fcntl.lockf(fd, fcntl.LOCK_UN, 1, 0)


def admit(fd, slots, timeout, threshold, *, started=None, check_only=False):
    deadline = (time.monotonic() if started is None else started) + timeout

    def time_left():
        remaining = deadline - time.monotonic()
        if remaining <= 0:
            raise TimeoutError(f"timed out after {timeout}s waiting for getfastq I/O admission")
        return remaining

    delay = 0.1
    previous = ""
    while True:
        time_left()
        value = pressure() if threshold else None
        if threshold and value is None:
            report("Linux I/O PSI unavailable, using slot limit only")
            threshold = 0
        if threshold and value >= threshold:
            reason = "pressure"
            message = f"waiting for PSI some avg10={value}% to drop below {threshold}%"
        else:
            slot = try_slot(fd, slots, check_only)
            if slot is not None:
                # Even nonblocking locks can stall on a shared filesystem.
                # acquire() closes the descriptor on timeout, releasing the slot.
                time_left()
                if not check_only:
                    report(f"acquired slot {slot}/{slots}, PSI some avg10={value if threshold else 'off'}")
                return slot
            reason = "busy"
            message = "waiting for pool policy" if check_only else f"waiting for one of {slots} slots"
        if previous != reason:
            report(message)
            previous = reason
        time.sleep(min(time_left(), random.uniform(delay / 2, delay)))
        delay = min(2.0, delay * 1.6)


def setting(name, value, maximum):
    if not re.fullmatch(r"0|[1-9][0-9]{0,7}", value) or int(value) > maximum:
        raise ValueError(f"invalid {name}: {value!r}")
    return int(value)


def prepare_pool(base):
    path = Path(base)
    if not path.is_absolute() or ".." in path.parts or path.is_symlink():
        raise ValueError("expected an absolute shared base directory without symlinks or traversal")
    path = path.resolve(strict=True)
    if not path.is_dir() or path.samefile("/") or re.search(r"[:,\r\n]", str(path)):
        raise ValueError("unsafe shared base directory")
    root = path / POOL_NAME
    _directory(root, private=True)
    if root.stat().st_mode & 0o777 != 0o700 or not os.access(root, os.R_OK | os.W_OK | os.X_OK):
        raise ValueError(f"unusable getfastq I/O directory: {root}")
    print(root)


def acquire(root, slots, timeout, threshold, *, check_only=False):
    """Keep the record lock in the calling process until command exit."""
    started = time.monotonic()
    fd, created = open_pool(root)
    try:
        # The file can be a separate bind mount from the directory.
        check_mount(fd, root)
        check_policy_mode(fd, created)
        # Move closed standard streams out of the way before locking so
        # command output can never overwrite the policy.
        if fd < 3:
            moved = fcntl.fcntl(fd, fcntl.F_DUPFD_CLOEXEC, 3)
            os.close(fd)
            fd = moved
        admit(fd, slots, timeout, 0 if check_only else threshold, started=started, check_only=check_only)
    except BaseException:
        os.close(fd)
        raise
    if check_only:
        os.close(fd)
        return None
    return fd


def main():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False,
                                     usage="%(prog)s [options] (--prepare-pool BASE | --check-pool | -- COMMAND ...)")
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--prepare-pool", metavar="BASE", help="create or verify the per-user directory and print its path")
    modes.add_argument("--check-pool", action="store_true", help="check the policy without reserving a slot")
    parser.add_argument("--pool", help="absolute prepared directory")
    parser.add_argument("--slots", default=os.environ.get("getfastq_io_slots", "0"),
                        help="1–999 concurrent commands, 0 disables all pool operations (default)")
    parser.add_argument("--wait-seconds", default=os.environ.get("getfastq_io_wait_seconds", "86400"),
                        help="admission deadline in seconds (default 86400)")
    parser.add_argument("--psi", default=os.environ.get("getfastq_io_psi", "0"),
                        help="pause at this Linux I/O some avg10 percentage (1–100, default 0 disables)")
    # Never interpret a command's arguments as options for the gate.
    argv = sys.argv[1:]
    split = argv.index("--") if "--" in argv else len(argv)
    options, command = argv[:split], argv[split + 1:]
    args = parser.parse_args(options)
    flags = [item.partition("=")[0] for item in options if item.startswith("--")]
    if len(set(flags)) != len(flags):
        parser.error("specify each option only once")
    if args.prepare_pool is not None and args.pool is not None:
        parser.error("--prepare-pool cannot be combined with --pool")
    if args.prepare_pool is not None or args.check_pool:
        if split != len(argv):
            parser.error("pool operations cannot be combined with -- COMMAND")
    elif not command or not command[0]:
        parser.error("choose one of --prepare-pool, --check-pool or -- COMMAND ...")
    slots = setting("--slots", args.slots, 999)
    if not slots:
        if command:
            return execute(command)
        return 0
    timeout = setting("--wait-seconds", args.wait_seconds, 99999999)
    if not timeout:
        raise ValueError("--wait-seconds must be positive")
    threshold = setting("--psi", args.psi, 100)
    # Keep newly created protocol files usable by the next worker even
    # under a restrictive umask. Restore the caller's mask before exec.
    mask = os.umask(0o077)
    try:
        if args.prepare_pool is not None:
            prepare_pool(args.prepare_pool)
            return 0
        pool = args.pool if args.pool is not None else os.environ.get("getfastq_io_dir", "")
        fd = acquire(Path(pool), slots, timeout, threshold, check_only=args.check_pool)
    finally:
        os.umask(mask)
    if fd is None:
        return 0
    try:
        # POSIX record locks survive exec in the same process, but are not
        # inherited by forked workers. Exit (including SIGKILL) releases them.
        os.set_inheritable(fd, True)
        return execute(command)
    finally:
        os.close(fd)


def execute(command):
    # Match subprocess restore_signals. Python ignores these signals at
    # startup and exec otherwise leaves them ignored by a native command.
    for name in ("SIGPIPE", "SIGXFZ", "SIGXFSZ"):
        sig = getattr(signal, name, None)
        if sig is not None:
            signal.signal(sig, signal.SIG_DFL)
    try:
        os.execvp(command[0], command)
    except OSError as exc:
        report(f"cannot execute {command[0]}: {exc}")
        return 127 if exc.errno == errno.ENOENT else 126


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (OSError, ValueError, NamespaceLockError) as error:
        report(error)
        sys.exit(1)
