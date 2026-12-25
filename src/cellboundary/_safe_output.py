"""Safe local output writing for command line bundles.

Outputs may contain pseudonymized identifiers and cohort structure, so
they are written with owner only permissions. A pre planted symlink at
an output name is refused rather than followed or replaced, and an
output that resolves to a supplied input file is refused before any
bytes are written. Writing goes through a temporary file in the target
directory and an atomic rename, so a failed write does not leave a
truncated report behind.
"""

from __future__ import annotations

import os
import secrets
from pathlib import Path
from typing import Iterable


def _resolved(path: Path) -> Path:
    return Path(path).resolve()


def ensure_output_dir(path: str | Path) -> Path:
    """Create an output directory, refusing a symlinked final component.

    A pre planted symlink as the output directory would redirect the
    whole bundle. Ancestor components above the named directory are
    not refused, because system paths such as a temporary directory
    are legitimately reached through symlinks on some platforms. That
    residual is stated plainly. The named directory itself is made
    owner only, so bundle file names are not listable by other users
    under a permissive umask.
    """
    target = Path(path)
    if target.is_symlink():
        raise ValueError(
            f"refusing symlinked output directory {target.name or target}")
    existed = target.is_dir()
    target.mkdir(parents=True, exist_ok=True, mode=0o700)
    if target.is_symlink() or not target.is_dir():
        raise ValueError(
            f"refusing symlinked output directory {target.name or target}")
    if not existed:
        # Only a directory created here is made owner only. Changing
        # permissions on a directory the user already had, which may
        # be a shared or current directory, would be a surprise.
        # Files inside are still written at 0600 either way.
        try:
            os.chmod(target, 0o700)
        except OSError:
            pass
    return target


def check_output_paths(
    outputs: Iterable[str | Path],
    inputs: Iterable[str | Path | None] = (),
) -> list[Path]:
    """Validate output paths before writing any of them.

    Refuses duplicate outputs, outputs that resolve to an input, and
    output names that are already symlinks or directories. Returns the
    output paths in order.
    """
    output_paths = [Path(path) for path in outputs]
    input_paths = [Path(path) for path in inputs if path is not None]
    resolved_outputs = [_resolved(path) for path in output_paths]
    if len(set(resolved_outputs)) != len(resolved_outputs):
        raise ValueError("output paths must be distinct")
    resolved_inputs = {_resolved(path) for path in input_paths}
    for path, resolved in zip(output_paths, resolved_outputs):
        if resolved in resolved_inputs:
            raise ValueError("output path must not overwrite an input file")
        if path.is_symlink():
            raise ValueError(f"refusing to write through symlinked output {path.name}")
        if path.is_dir():
            raise ValueError(f"output path is a directory {path.name}")
        for input_path in input_paths:
            if path.exists() and input_path.exists() and path.samefile(input_path):
                raise ValueError("output path must not overwrite an input file")
    return output_paths


def safe_write_bytes(
    path: str | Path,
    data: bytes,
    *,
    inputs: Iterable[str | Path | None] = (),
) -> Path:
    """Write bytes atomically with 0600 permissions, refusing symlinks."""
    target = check_output_paths([path], inputs)[0]
    if target.parent != Path("."):
        # Only the immediate parent is created here. Bundle commands
        # call ensure_output_dir first, which refuses a symlinked
        # output directory and makes it owner only. A generic file
        # parent may legitimately be reached through a system symlink,
        # so it is not refused here. Its identity is captured below
        # and rechecked before the rename, which narrows the swap
        # race to the rename itself rather than the whole write.
        target.parent.mkdir(parents=True, exist_ok=True, mode=0o700)
    # Recheck after creating the parent directory. The directory may
    # have been created by another process with a planted name inside.
    check_output_paths([target], inputs)
    parent_stat = target.parent.stat()
    parent_identity = (parent_stat.st_dev, parent_stat.st_ino)
    flags = os.O_WRONLY | os.O_CREAT | os.O_EXCL
    if hasattr(os, "O_NOFOLLOW"):
        flags |= os.O_NOFOLLOW
    temp_path: Path | None = None
    try:
        for _ in range(100):
            candidate = target.parent / f".cellboundary-{secrets.token_hex(8)}.tmp"
            try:
                fd = os.open(candidate, flags, 0o600)
            except FileExistsError:
                continue
            temp_path = candidate
            break
        else:
            raise ValueError("could not create a temporary output file")
        with os.fdopen(fd, "wb") as handle:
            handle.write(data)
            handle.flush()
            os.fsync(handle.fileno())
        os.chmod(temp_path, 0o600)
        # A symlink planted while writing must not be replaced either,
        # and the parent directory must still be the one checked.
        if target.is_symlink():
            raise ValueError(f"refusing to write through symlinked output {target.name}")
        current_parent = target.parent.stat()
        if (current_parent.st_dev, current_parent.st_ino) != parent_identity:
            raise ValueError("output directory changed while writing")
        check_output_paths([target], inputs)
        os.replace(temp_path, target)
        temp_path = None
        os.chmod(target, 0o600)
        # Fsync the directory so the rename itself is durable.
        try:
            dir_fd = os.open(target.parent, os.O_RDONLY)
            try:
                os.fsync(dir_fd)
            finally:
                os.close(dir_fd)
        except OSError:
            pass
    finally:
        if temp_path is not None and temp_path.exists():
            temp_path.unlink()
    return target


def safe_write_text(
    path: str | Path,
    text: str,
    *,
    inputs: Iterable[str | Path | None] = (),
) -> Path:
    return safe_write_bytes(path, text.encode("utf-8"), inputs=inputs)
